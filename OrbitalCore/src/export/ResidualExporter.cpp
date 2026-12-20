#include "ExportInternal.h"
#include "obs/RwoMetadata.h"
#include "orbital_core/Constants.h"
#include "orbital_core/TimeScale.h"
#include "orbital_core/Types.h"
#include "orbital_core/Photometry.h"
#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace orbital_core::export_detail {
	namespace {
		[[nodiscard]] std::string fixedWidthRwoObjectName(std::string name, std::size_t width)
		{
			name = sanitizePathPart(std::move(name));
			std::erase(name, ' ');
			name.resize(width, ' ');
			return name;
		}

		[[nodiscard]] double positiveOr(double value, double fallback) noexcept
		{
			return std::isfinite(value) && value > 0.0 ? value : fallback;
		}

		[[nodiscard]] int decimalDigitsForAccuracy(double accuracy) noexcept
		{
			if (!(std::isfinite(accuracy) && accuracy > 0.0))
				return 6;
			const double digits = -std::log10(accuracy);
			const int rounded = static_cast<int>(std::lround(digits));
			return std::clamp(rounded, 0, 10);
		}

		[[nodiscard]] std::string dateFieldsForRwo(double jd, double accuracyDays)
		{
			int year = 0;
			int month = 0;
			double dayFrac = 0.0;
			Convertors::jdToYMD(jd, year, month, dayFrac);

			const int decimals = decimalDigitsForAccuracy(accuracyDays);
			const int dayWidth = decimals > 0 ? 3 + decimals : 2;

			std::ostringstream day;
			day << std::setfill('0') << std::fixed << std::setprecision(decimals) << std::setw(dayWidth) << dayFrac;

			std::ostringstream os;
			os << std::setw(4) << year << ' ' << std::setfill('0') << std::setw(2) << month << ' ' << std::setfill(' ')
			   << std::left << std::setw(13) << day.str() << std::right << std::setfill(' ');
			return os.str();
		}

		[[nodiscard]] std::string compactDateFields(const ObsNode& obs, double rwoJd, double accuracyDays)
		{
			if (!obs.hasSplitUtc)
				return dateFieldsForRwo(rwoJd, accuracyDays);

			int mjdDay = obs.utcMjdDay;
			double seconds = obs.utcSecondsOfDay;
			const auto targetScale = time::legacyObservationScale(obs.JD);
			if (obs.timeScale != targetScale) {
				const double sourceMjd = static_cast<double>(mjdDay) + seconds / Constants::SECONDS_PER_DAY;
				const double targetMjd = time::fromMjdTt(time::toMjdTt(sourceMjd, obs.timeScale), targetScale);
				if (!std::isfinite(targetMjd))
					throw std::invalid_argument("RWO epoch time conversion unavailable");
				mjdDay = static_cast<int>(std::floor(targetMjd));
				seconds = (targetMjd - mjdDay) * Constants::SECONDS_PER_DAY;
			}

			const int decimals = std::clamp(static_cast<int>(std::ceil(-std::log10(accuracyDays) - 1e-10)), 0, 14);
			const int minimumDecimals =
			    std::min(decimals, obs.hasTimeAccuracy ? decimalDigitsForAccuracy(accuracyDays) : 6);
			const auto scale = static_cast<long long>(std::pow(10.0, decimals));
			auto ticks = static_cast<long long>(std::llround(seconds / Constants::SECONDS_PER_DAY * scale));
			if (seconds < Constants::SECONDS_PER_DAY && ticks >= scale) {
				++mjdDay;
				ticks = 0;
			}

			int year = 0;
			int month = 0;
			double day = 0.0;
			Convertors::jdToYMD(2400000.5 + mjdDay, year, month, day);
			std::ostringstream result;
			result << std::setw(4) << year << ' ' << std::setfill('0') << std::setw(2) << month << ' ' << std::setw(2)
			       << static_cast<int>(day);
			if (seconds >= Constants::SECONDS_PER_DAY && obs.timeScale == time::Scale::UTC &&
			    targetScale == time::Scale::UTC) {
				const int secDecimals = std::clamp(
				    static_cast<int>(std::ceil(-std::log10(accuracyDays * Constants::SECONDS_PER_DAY) - 1e-10)), 0, 9);
				result << "T23:59:" << std::fixed << std::setprecision(secDecimals)
				       << std::setw(secDecimals ? 3 + secDecimals : 2) << 60.0 + seconds - Constants::SECONDS_PER_DAY;
			} else if (decimals > 0) {
				std::ostringstream fraction;
				fraction << std::setfill('0') << std::setw(decimals) << ticks;
				std::string digits = fraction.str();
				while (static_cast<int>(digits.size()) > minimumDecimals && digits.back() == '0')
					digits.pop_back();
				if (!digits.empty())
					result << '.' << digits;
			}
			return result.str();
		}

		[[nodiscard]] std::string raFields(double radians)
		{
			int h = 0;
			int m = 0;
			double s = 0.0;
			Convertors::radiansToHMS(Helpers::wrapTwoPi(radians), h, m, s);

			std::ostringstream os;
			os << std::setfill('0') << std::setw(2) << h << ' ' << std::setw(2) << m << ' ' << std::fixed
			   << std::setprecision(3) << std::setw(6) << s << std::setfill(' ');
			return os.str();
		}

		[[nodiscard]] std::string decFields(double radians)
		{
			int d = 0;
			int m = 0;
			double s = 0.0;
			Convertors::radiansToDMS(radians, d, m, s);

			std::ostringstream os;
			os << (radians < 0.0 ? '-' : '+') << std::setfill('0') << std::setw(2) << std::abs(d) << ' ' << std::setw(2)
			   << m << ' ' << std::fixed << std::setprecision(2) << std::setw(5) << s << std::setfill(' ');
			return os.str();
		}

		struct IndexedResidual {
			const Residual* residual{};
			bool selected{};
		};

		[[nodiscard]] std::vector<IndexedResidual> indexResiduals(const FitResult& fit, std::size_t count)
		{
			const auto& diagnostics = fit.allResiduals.data();
			const auto& fitted = fit.residuals.data();
			const auto& kept = fit.keptObsIndices;
			if (!diagnostics.empty() && diagnostics.size() != count)
				throw std::invalid_argument("Diagnostic residual count does not match observations");
			const bool implicitSelection = kept.empty() && fitted.size() == count;
			if (!implicitSelection && fitted.size() != kept.size())
				throw std::invalid_argument("Fitted residual count does not match observation selection");

			std::vector<IndexedResidual> index(count);
			for (std::size_t i = 0; i < diagnostics.size(); ++i)
				index[i].residual = &diagnostics[i];

			// Use the fit weights for selected rows. Station and time alone do not identify a measurement.
			for (std::size_t row = 0; row < fitted.size(); ++row) {
				const auto i = kept.empty() ? row : kept[row];
				if (i >= count || index[i].selected)
					throw std::invalid_argument("Invalid or duplicate residual selection index");
				index[i] = {&fitted[row], true};
			}
			return index;
		}

		[[nodiscard]] const char* errmodName(AstrometricWeightProfile profile) noexcept
		{
			switch (profile) {
				case AstrometricWeightProfile::Vfcc17:
					return "vfcc17";
				case AstrometricWeightProfile::Uniform:
					return "uniform";
			}
			return "unknown";
		}

		struct WeightedResidualRow {
			const ObsNode* obs{nullptr};
			const Residual* residual{nullptr};
			double draArcsec{0.0};
			double ddecArcsec{0.0};
			double chi{0.0};
			double sigmaRaArcsec{1.0};
			double sigmaDecArcsec{1.0};
			bool forceWeightRa{false};
			bool forceWeightDec{false};
			std::string date;
			std::string magString;
			double magSigma{-1.0};
			double magResidual{0.0};
			int magSelected{0};
			bool magResidualDefined{false};
			bool selected{true};
		};

		[[nodiscard]] std::string formatFixedField(double value, int width, int precision)
		{
			if (!std::isfinite(value))
				throw std::invalid_argument("Non-finite RWO field");
			std::ostringstream os;
			os.imbue(std::locale::classic());
			os << std::fixed << std::setprecision(precision) << std::setw(width) << value;
			std::string text = os.str();
			if (static_cast<int>(text.size()) <= width &&
			    (value == 0 || std::abs(value) >= 0.5 * std::pow(10.0, -precision)))
				return text;
			for (int digits = std::max(0, width - 6); digits >= 0; --digits) {
				os.str({});
				os.clear();
				os << std::uppercase << std::scientific << std::setprecision(digits) << std::setw(width) << value;
				if (static_cast<int>(os.str().size()) <= width)
					return os.str();
			}
			throw std::invalid_argument("RWO numeric field cannot fit its fixed width");
		}

		[[nodiscard]] double computePhotometricResiduals(std::vector<WeightedResidualRow>& rows, ExportSession& session)
		{
			const bool comet = session.context.cometPhotometry;
			const bool all = session.context.fitResult->allResiduals.count() != 0;
			double squaredResiduals = 0.0;
			double squaredWeights = 0.0;
			for (WeightedResidualRow& row : rows) {
				row.magString = photometry::formatMagnitude(row.obs->MAG, row.obs->magBand, row.obs->magString);
				const bool included = all || row.selected;
				const auto evaluation = comet ? photometry::evaluateComet(*row.residual, session.comet(), included)
				                              : photometry::evaluate(*row.residual, session.asteroid(), included);
				row.magSigma = evaluation.sigma > 0.0 ? evaluation.sigma : -1.0;
				row.magSelected = evaluation.selected ? 1 : 0;
				row.magResidualDefined = evaluation.residual.has_value();
				row.magResidual = evaluation.residual.value_or(0.0);
				if (comet && evaluation.selected && evaluation.residual && evaluation.sigma > 0.0) {
					const double weight = 1.0 / evaluation.sigma;
					squaredResiduals += std::pow(*evaluation.residual * weight, 2);
					squaredWeights += weight * weight;
				}
			}
			return comet ? (squaredWeights > 0.0 ? std::sqrt(squaredResiduals / squaredWeights) : -1.0)
			             : session.asteroid().rms;
		}

		[[nodiscard]] std::string magnitudeBlockForRwo(const WeightedResidualRow& row)
		{
			if (row.magString.find_first_not_of(' ') == std::string::npos)
				return std::string(19, ' ');

			std::string text(19, ' ');
			text.replace(0, 6, row.magString.substr(0, 6));
			if (row.magSigma >= 0.0)
				text.replace(7, 5, formatFixedField(row.magSigma, 5, 2));
			if (row.magResidualDefined)
				text.replace(13, 6, formatFixedField(row.magResidual, 6, 2));
			return text;
		}

		void writeResidualHeader(std::ostream& os, const ExportContext& context, std::size_t selected, double rmsMag)
		{
			const auto& fit = *context.fitResult;
			const auto value = [&os](double number) {
				if (!std::isfinite(number)) {
					os << "unavailable";
				} else if (number != 0.0 && (std::abs(number) < 1e-5 || std::abs(number) >= 1e7)) {
					os << std::scientific << std::setprecision(5) << number;
				} else {
					os << std::fixed << std::setprecision(5) << number;
				}
			};
			os << "Format: " << readableOrbitFormatVersion << "\n\n"
			   << context.objectName << " - observations and residuals\n\n"
			   << std::left << std::setw(19) << "Observations" << selected << " / " << context.observations.size()
			   << '\n'
			   << std::setw(19) << "Solution" << (fit.converged ? "Converged" : "Not converged") << " ("
			   << fit.iterations << (fit.iterations == 1 ? " iteration)\n" : " iterations)\n") << std::setw(19)
			   << "RMS";
			value(fit.cost);
			os << " arcsec\n" << std::setw(19) << "Normalized RMS";
			value(fit.normalizedRms);
			os << '\n';
			if (std::isfinite(rmsMag) && rmsMag >= 0.0) {
				os << std::setw(19) << "Photometric RMS";
				value(rmsMag);
				os << " mag\n";
			}
			os << std::setw(19) << "Weight profile"
			   << (context.useWeights ? errmodName(context.weightProfile) : "disabled") << '\n'
			   << std::setw(19) << "Sigma clipping" << fit.sigmaClipRejected << " rejected, " << fit.sigmaClipPassesRun
			   << (fit.sigmaClipPassesRun == 1 ? " pass\n\n" : " passes\n\n") << std::right << std::defaultfloat
			   << std::setprecision(17);
		}

	}  // namespace

	void writeResiduals(ExportSession& session)
	{
		const auto& context = session.context;
		const bool compact = context.format == OrbitFileFormat::Readable;
		const auto file = session.directory / orbitFiles(context.format).residuals;
		if (std::ranges::find(session.report.files, file) != session.report.files.end())
			return;
		const FitResult& fit = *context.fitResult;
		const std::size_t nameWidth = compact ? 12 : 9;
		const auto name = fixedWidthRwoObjectName(Helpers::unpackMpcPackedDesignation(context.objectName), nameWidth);
		const std::string headingGap(nameWidth - 6, ' ');
		const char* residualGap = compact ? " " : "";

		const auto index = indexResiduals(fit, context.observations.size());

		std::vector<WeightedResidualRow> rows;
		rows.reserve(context.observations.size());
		std::size_t dateWidth = 21;
		double astSumSq = 0.0;
		std::size_t astSelectedCount = 0;

		for (std::size_t i = 0; i < context.observations.size(); ++i) {
			const ObsNode& obs = context.observations[i];
			if (obs.radar)
				continue;
			const Residual* residual = index[i].residual;
			if (!residual || !residual->astrometricWeight)
				throw std::runtime_error("RWO export requires final-fit residual weights");
			const auto& weight = *residual->astrometricWeight;
			if (!(std::isfinite(weight.sigmaRaArcsec) && weight.sigmaRaArcsec > 0.0 &&
			      std::isfinite(weight.sigmaDecArcsec) && weight.sigmaDecArcsec > 0.0 &&
			      std::isfinite(weight.chiSquared) && weight.chiSquared >= 0.0) ||
			    (weight.postFitChiSquared &&
			     (!std::isfinite(*weight.postFitChiSquared) || *weight.postFitChiSquared < 0.0)))
				throw std::runtime_error("RWO export received invalid final-fit residual weights");

			WeightedResidualRow row;
			row.obs = &obs;
			row.residual = residual;
			const double accuracy = positiveOr(obs.timeAccuracyDays, 1.0e-6);
			const double jd = obs::rwoEpochJd(obs.JD, obs.timeScale);
			row.date = compact ? compactDateFields(obs, jd, accuracy) : dateFieldsForRwo(jd, accuracy);
			dateWidth = std::max(dateWidth, row.date.size());
			row.draArcsec = residual->dRA_arcsec;
			row.ddecArcsec = residual->dDEC_arcsec;
			row.sigmaRaArcsec = weight.sigmaRaArcsec;
			row.sigmaDecArcsec = weight.sigmaDecArcsec;
			row.forceWeightRa = weight.forceWeightRa;
			row.forceWeightDec = weight.forceWeightDec;
			row.selected = index[i].selected;

			row.chi = std::sqrt(weight.postFitChiSquared.value_or(weight.chiSquared));

			if (row.selected) {
				astSumSq += weight.chiSquared;
				astSelectedCount += 2;
			}

			rows.push_back(std::move(row));
		}

		const double rmsMag = computePhotometricResiduals(rows, session);

		for (std::size_t i = 0; i < context.observations.size(); ++i) {
			const auto& obs = context.observations[i];
			if (!obs.radar || !index[i].selected)
				continue;
			const auto* residual = index[i].residual;
			if (!residual || !residual->radar)
				throw std::runtime_error("RWO export requires radar residuals");
			astSumSq += residual->radar->chiSquared;
			astSelectedCount += obs.radar->dimensions();
		}

		const double rmsAst = astSelectedCount > 0 ? std::sqrt(astSumSq / astSelectedCount) : 0.0;
		const std::size_t extraDateWidth = dateWidth - 21;
		auto os = openTextFile(file);
		if (compact) {
			writeResidualHeader(os, context, std::ranges::count(index, true, &IndexedResidual::selected), rmsMag);
		} else {
			os << "version =   2\n";
			if (context.cometPhotometry)
				os << "! TRAJECTA_PHOTOMETRY comet K1=" << context.photometry.cometK1
				   << " K2=" << context.photometry.cometK2
				   << " PHCOF=" << context.photometry.cometNuclearPhaseCoefficient << '\n';
			os << "! OC_OBJECT " << nlohmann::json(context.objectName).dump() << '\n';
			os << "errmod  = '" << errmodName(context.weightProfile) << "'\n";
			os << std::uppercase << std::scientific << std::setprecision(5);
			os << "RMSast  = " << std::setw(13) << rmsAst << '\n';
			if (rmsMag >= 0.0)
				os << "RMSmag  = " << std::setw(13) << rmsMag << '\n';
			os << std::defaultfloat << std::setprecision(17);
			os << "END_OF_HEADER\n";
		}
		os << "! Object" << headingGap << "Obser ============= Date =============" << std::string(extraDateWidth, '=')
		   << " ================== Right Ascension =================" << (compact ? "=" : "") << "  "
		   << "================= Declination =====================" << (compact ? "=" : "")
		   << " ==== Magnitude ==== Ast Obs  Residual SEL\n";
		os << "! Design" << headingGap << "K T N YYYY MM DD.dddddddddd" << std::string(extraDateWidth, 'd')
		   << "   Accuracy HH MM SS.sss  Accuracy      RMS  F     Bias" << residualGap << "    Resid sDD MM "
		   << "SS.ss  Accuracy      RMS  F     Bias" << residualGap
		   << "    Resid Val  B   RMS  Resid Cat Cod       Chi A M\n";

		for (const WeightedResidualRow& row : rows) {
			const ObsNode& obs = *row.obs;
			if (!compact)
				os << "! OC_INPUT " << obs::rwoInputMetadata(obs, context.gaiaPhotocenterRadiusKm).dump() << '\n';
			os << ' ' << name;
			if (obs.rovingObserver && (obs.isSatellite || !obs.rovingObserver->valid()))
				throw std::invalid_argument("Invalid roving observer geometry for RWO");
			if (!obs.rovingObserver && (obs.note2 == 'V' || obs.obsCode == "247" || obs.obsCode == "270"))
				throw std::invalid_argument("RWO roving observer requires original terrestrial coordinates");
			const char tech = obs.rovingObserver ? 'V' : obs.isSatellite ? 'S' : obs.note2 == ' ' ? 'C' : obs.note2;
			os << (obs.isSatellite ? " S " : " O ") << tech << ' ';
			if (obs.note1 != ' ')
				os << obs.note1;
			else
				os << ' ';
			const double timeAccuracyDays = positiveOr(obs.timeAccuracyDays, 1.0e-6);
			const double raAccuracyArcsec = positiveOr(obs.raAccuracyArcsec, 1.5e-2);
			const double decAccuracyArcsec = positiveOr(obs.decAccuracyArcsec, 1.0e-2);

			const double rawRa = obs.submittedRaRad();
			const double rawDec = obs.submittedDecRad();

			os << ' ' << std::left << std::setw(static_cast<int>(dateWidth)) << row.date << std::right;
			os << ' ' << std::uppercase << std::scientific << std::setprecision(3) << std::setw(10) << timeAccuracyDays
			   << std::defaultfloat << ' ';
			os << raFields(rawRa);
			os << ' ' << std::uppercase << std::scientific << std::setprecision(3) << std::setw(10) << raAccuracyArcsec
			   << std::defaultfloat << ' ';
			os << formatFixedField(row.sigmaRaArcsec, 8, 3) << ' ' << (row.forceWeightRa ? 'T' : 'F') << ' '
			   << formatFixedField(obs.biasRaArcsec * std::cos(rawDec), 8, 3) << residualGap
			   << formatFixedField(row.draArcsec, 9, 3) << ' ';
			os << decFields(rawDec);
			os << ' ' << std::uppercase << std::scientific << std::setprecision(3) << std::setw(10) << decAccuracyArcsec
			   << std::defaultfloat << ' ';
			os << formatFixedField(row.sigmaDecArcsec, 8, 3) << ' ' << (row.forceWeightDec ? 'T' : 'F') << ' '
			   << formatFixedField(obs.biasDecArcsec, 8, 3) << residualGap << formatFixedField(row.ddecArcsec, 9, 3)
			   << ' ';
			os << magnitudeBlockForRwo(row) << "   ";
			os << (obs.catalogCode == ' ' ? ' ' : obs.catalogCode) << ' ' << std::setw(3) << obs.obsCode << "    "
			   << formatFixedField(row.chi, 6, 2) << ' ' << (row.selected ? 1 : 0) << ' ' << row.magSelected << '\n';
			os << std::defaultfloat << std::setprecision(17);
			if (obs.isSatellite || obs.rovingObserver) {
				os << ' ' << name << (obs.isSatellite ? " S s " : " O v ") << obs.note1 << ' ' << std::left;
				if (compact)
					os << std::setw(static_cast<int>(dateWidth)) << row.date;
				else
					os << row.date.substr(0, 16);
				os << std::right;
			}
			if (obs.isSatellite) {
				const auto eq = Helpers::eclToEcv(obs.satelliteOffsetEclAu);
				if (compact) {
					constexpr double kmPerAu = Constants::AU_IN_METERS / 1000.0;
					os << " 1" << std::fixed << std::setprecision(12);
					for (double component : {eq.x, eq.y, eq.z})
						os << ' ' << std::setw(23) << component * kmPerAu;
				} else {
					os << " 2" << std::fixed << std::setprecision(16) << std::setw(24) << eq.x << std::setw(24) << eq.y
					   << std::setw(24) << eq.z;
				}
				os << ' ' << obs.obsCode << '\n' << std::defaultfloat << std::setprecision(17);
			} else if (obs.rovingObserver) {
				const auto& position = *obs.rovingObserver;
				const double longitude =
				    position.longitudeDeg < 0.0 ? position.longitudeDeg + 360.0 : position.longitudeDeg;
				os << ' ' << formatFixedField(longitude, 10, 6) << ' ' << formatFixedField(position.latitudeDeg, 10, 6)
				   << ' ' << formatFixedField(position.heightMeters, 8, 1) << ' ' << obs.obsCode << '\n';
			}
		}

		if (std::ranges::any_of(context.observations, [](const auto& obs) { return obs.radar.has_value(); })) {
			if (compact) {
				os << "! Object      Obser ====== Date =======  ============ Radar range/range rate (km or km/d) "
				      "=========== Station    Residual\n";
				os << "! Design      K T N YYYY MM DD hh:mm:ss         Measure  Accuracy       rms F        Bias"
				      "       Resid TRX RCX       Chi S\n";
			} else {
				os << "! Object   Obser ====== Date =======  ============ Radar range/range rate (km or km/d) "
				      "============= "
				      "Station    Residual\n";
				os << "! Design   K T N YYYY MM DD hh:mm:ss        Measure     Accuracy    rms    F      Bias      "
				      " "
				      "Resid TRX "
				      "RCX  "
				      "   Chi   S\n";
			}
		}
		for (std::size_t i = 0; i < context.observations.size(); ++i) {
			const auto& obs = context.observations[i];
			if (!obs.radar)
				continue;
			const auto* residual = index[i].residual;
			if (!residual || !residual->radar)
				throw std::runtime_error("Radar export requires final-fit residuals");
			int year, month;
			double day;
			Convertors::jdToYMD(obs::rwoEpochJd(obs.JD, obs.timeScale) + 0.5 / Constants::SECONDS_PER_DAY, year, month,
			                    day);
			const int seconds = static_cast<int>(std::floor((day - std::floor(day)) * 86400.0));
			const auto write = [&](const auto& channel, char type, double factor) {
				if (!channel)
					return;
				if (!compact) {
					os << "! OC_RADAR " << std::setprecision(17) << obs.radar->frequencyHz << ' '
					   << obs.radar->frequencyIsReference << ' ' << obs.radar->surfaceRadiusKm.value_or(0.0) << ' '
					   << channel->observed << ' ' << channel->sigma << ' ' << obs.JD << ' ' << obs.hasSplitUtc << ' '
					   << obs.utcMjdDay << ' ' << obs.utcSecondsOfDay;
					if (obs.timeScale != time::legacyObservationScale(obs.JD))
						os << ' ' << static_cast<int>(obs.timeScale);
					os << '\n';
				}
				os << ' ' << name << ' ' << type << ' '
				   << (obs.radar->returnType == obs::RadarReturn::Surface ? 's' : 'c') << "   " << std::setfill('0')
				   << std::setw(4) << year << ' ' << std::setw(2) << month << ' ' << std::setw(2)
				   << static_cast<int>(day) << ' ' << std::setw(2) << seconds / 3600 << ':' << std::setw(2)
				   << seconds / 60 % 60 << ':' << std::setw(2) << seconds % 60 << std::setfill(' ')
				   << formatFixedField(channel->observed * factor, 16, 5) << ' '
				   << formatFixedField(channel->sigma * std::abs(factor), 9, 5) << ' '
				   << formatFixedField(channel->sigma * std::abs(factor), 9, 5) << " F " << formatFixedField(0.0, 11, 5)
				   << ' ' << formatFixedField(channel->residual * factor, 11, 5) << ' ' << obs.radar->transmitter << ' '
				   << obs.obsCode << ' ' << formatFixedField(std::abs(channel->residual / channel->sigma), 9, 2) << ' '
				   << index[i].selected << '\n'
				   << std::defaultfloat << std::setprecision(17);
			};
			constexpr double cKmSec = Constants::AU_PER_DAY * Constants::AU_IN_METERS / 1000.0 / 86400.0;
			write(residual->radar->delaySeconds, 'R', cKmSec / 2.0);
			write(residual->radar->dopplerHz, 'V', -cKmSec * 86400.0 / (2.0 * obs.radar->frequencyHz));
		}
		os.close();
		session.report.files.push_back(file);
	}

}  // namespace orbital_core::export_detail
