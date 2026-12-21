#include "ExportInternal.h"
#include "ReadableLayout.h"
#include "orbital_core/IEphemerisSource.h"
#include "orbital_core/TimeScale.h"
#include "orbital_core/Types.h"
#include "orbital_core/hazard/PhaClassifier.h"
#include "hazard/CloseApproachKinematics.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace orbital_core::export_detail {
	void writeCovarianceHeader(std::ostream& os, const FitResult& fit, bool available)
	{
		if (available)
			os << "Covariance: objective-scaled; covariance objective scale: "
			   << readableNumber(fit.uncertainty.covarianceObjectiveScale) << '\n';
		else
			os << "Covariance: unavailable\n";
	}

	void writeReadableMatrix(std::ostream& os, const Eigen::MatrixXd& matrix, const std::vector<std::string>& names,
	                         const char* title)
	{
		os << std::scientific << std::setprecision(16) << title << "\n";
		os << std::setw(16) << "";
		for (const auto& name : names)
			os << std::setw(26) << name;
		os << '\n';
		for (Eigen::Index row = 0; row < matrix.rows(); ++row) {
			os << std::left << std::setw(16) << names.at(static_cast<std::size_t>(row)) << std::right;
			for (Eigen::Index col = 0; col < matrix.cols(); ++col)
				os << std::setw(26) << matrix(row, col);
			os << '\n';
		}
		os << '\n';
	}

	namespace {
		[[nodiscard]] const char* readableModelName(NgModel model)
		{
			switch (model) {
				case NgModel::None:
					return "none";
				case NgModel::MarsdenH2O:
					return "Marsden H2O";
				case NgModel::MarsdenCO:
					return "Marsden CO";
				case NgModel::InverseSquare:
					return "inverse-square";
				case NgModel::Yarkovsky:
					return "Yarkovsky";
			}
			throw std::invalid_argument("Unknown non-gravitational model");
		}

		[[nodiscard]] std::string readableDecimal(double value)
		{
			auto result = readableNumber(value);
			if (result.find_first_of(".eE") == std::string::npos)
				result += ".0";
			return result;
		}

		void writeMagnitude(std::ostream& os, const char* label, const char* symbol, const auto& photo,
		                    const std::optional<double>& orbital)
		{
			if (!photo.absoluteMagnitude || !std::isfinite(*photo.absoluteMagnitude))
				return;
			const auto flags = os.flags();
			const auto precision = os.precision();
			os << label << ": " << std::fixed << std::setprecision(2) << *photo.absoluteMagnitude << " mag\n";
			os << std::defaultfloat << std::setprecision(3);
			if (const auto sigma = photo.measurementSigma; sigma && std::isfinite(*sigma) && *sigma >= 0.0)
				os << symbol << " sigma (photometric): " << *sigma << " mag\n";
			if (orbital && std::isfinite(*orbital) && *orbital >= 0.0)
				os << symbol << " sigma (orbit): " << *orbital << " mag\n";
			os.flags(flags);
			os.precision(precision);
		}

		void writeReadableHeader(std::ostream& os, ExportSession& session, const OrbitProjection& projection,
		                         std::string_view type)
		{
			const auto& context = session.context;
			const auto& fit = *context.fitResult;
			os << "Format: " << readableOrbitFormatVersion << "\n\n"
			   << context.objectName << " - " << type << " orbit\n"
			   << "Epoch: MJD " << readableNumber(projection.epochMjdTdb) << " TDB\n"
			   << "Center: Sun; frame: ECLM J2000\n";
			writeCovarianceHeader(os, fit, projection.hasCovariance());
			if (fit.ephemerides) {
				const auto& eph = *fit.ephemerides;
				if (!eph.planetaryName.empty()) {
					os << "Planetary ephemeris: " << eph.planetaryName;
					if (!eph.planetaryFile.empty())
						os << " (" << eph.planetaryFile << ')';
					os << '\n';
				} else
					os << "Planetary ephemeris: not loaded\n";
				if (!eph.asteroidFile.empty())
					os << "Asteroid ephemeris: " << eph.asteroidFile
					   << (eph.asteroidUsed ? " (used)\n" : " (loaded, not used)\n");
				else
					os << "Asteroid ephemeris: not loaded\n";
			}
			const auto& ng = fit.finalNonGrav;
			if (ng.enabled()) {
				os << "Non-gravitational model: " << readableModelName(ng.model()) << "; fitted: ";
				if (ng.numFitParams() == 0)
					os << "none";
				const auto mask = ng.fitParameterMask();
				const char* separator = "";
				for (const auto& field : readable::ngFields) {
					if (hasNgParameter(mask, field.mask)) {
						os << separator << field.name;
						separator = ", ";
					}
				}
				os << '\n';
				const std::array values{ng.A1(), ng.A2(), ng.A3(), ng.DT()};
				for (std::size_t i = 0; i < values.size(); ++i) {
					const auto& field = readable::ngFields[i];
					os << field.name << ": " << values[i] << ' ' << field.unit
					   << (hasNgParameter(mask, field.mask) ? " (fitted)\n" : " (fixed or inactive)\n");
				}
			}
			if (!context.cometPhotometry) {
				const auto& photo = session.asteroid();
				writeMagnitude(os, "Absolute magnitude H", "H", photo, fit.uncertainty.absoluteMagnitudeOrbitSigma);
				os << "Photometric slope G: " << readableNumber(context.photometry.asteroidG) << '\n';
			} else {
				const auto& photo = session.comet();
				writeMagnitude(os, "M1", "M1", photo.total, fit.uncertainty.cometTotalMagnitudeOrbitSigma);
				writeMagnitude(os, "M2", "M2", photo.nuclear, fit.uncertainty.cometNuclearMagnitudeOrbitSigma);
				os << "Comet photometry: K1=" << readableDecimal(context.photometry.cometK1)
				   << "; K2=" << readableDecimal(context.photometry.cometK2)
				   << "; phase coefficient=" << readableDecimal(context.photometry.cometNuclearPhaseCoefficient)
				   << '\n';
			}
			os << '\n';
		}

		void writeReadableParameters(std::ostream& os, const Orbit* elements, const OrbitProjection& projection,
		                             const std::vector<std::string>& names, const std::vector<std::string>& units)
		{
			const auto& values = projection.values;
			const auto& covariance = projection.covariance;
			const bool hasCovariance = projection.hasCovariance();
			os << std::left << std::setw(18) << "Parameter" << std::right << std::setw(26) << "Value" << std::setw(26)
			   << "1-sigma" << "  Unit\n";
			for (Eigen::Index i = 0; i < values.size(); ++i) {
				os << std::left << std::setw(18) << names.at(static_cast<std::size_t>(i)) << std::right << std::setw(26)
				   << values(i);
				if (hasCovariance && std::isfinite(projection.sigmas(i)))
					os << std::setw(26) << projection.sigmas(i);
				else
					os << std::setw(26) << "unavailable";
				os << "  " << units.at(static_cast<std::size_t>(i)) << '\n';
			}
			if (elements && elements->getExcentricity() > 0.0 && std::isfinite(elements->getExcentricity()) &&
			    elements->getTimeOfPerihelion() > 0.0 && std::isfinite(elements->getTimeOfPerihelion()))
				os << "\nTp: MJD " << readableNumber(time::mjdFromJd(elements->getTimeOfPerihelion()))
				   << " TDB (osculating)\n";
			if (!hasCovariance) {
				os << '\n';
				return;
			}
			os << "\nMatrix order and units:\n";
			for (std::size_t i = 0; i < names.size(); ++i)
				os << names[i] << " [" << units[i] << "]\n";
			os << '\n';
			writeReadableMatrix(os, covariance, names, "Objective-scaled covariance matrix:");
			if (const auto& spectrum = projection.spectrum) {
				os << "Covariance modes\n"
				      "Modes and weak direction depend on the displayed parameters and units.\n"
				   << std::left << std::setw(12) << "Mode" << std::right << std::setw(32)
				   << "Signed sqrt(abs(eigenvalue))" << '\n';
				for (Eigen::Index i = 0; i < spectrum->signedSigmas.size(); ++i) {
					os << std::left << std::setw(12) << i + 1 << std::right << std::setw(32)
					   << spectrum->signedSigmas(i);
					if (i + 1 == spectrum->signedSigmas.size())
						os << "  largest eigenvalue";
					os << '\n';
				}
				os << "\nWeak direction\n"
				   << std::left << std::setw(18) << "Parameter" << std::right << std::setw(26) << "Component" << '\n';
				for (Eigen::Index i = 0; i < spectrum->weakDirection.size(); ++i)
					os << std::left << std::setw(18) << names.at(static_cast<std::size_t>(i)) << std::right
					   << std::setw(26) << spectrum->weakDirection(i) << '\n';
				os << '\n';
			}
			if (const auto inverse = inverseCovariance(covariance, OrbitFileFormat::Readable))
				writeReadableMatrix(os, *inverse, names, "Inverse of the objective-scaled covariance matrix:");
			else
				os << "Inverse of the objective-scaled covariance matrix: unavailable\n";
		}

		void writeReadableOrbit(ExportSession& session, const std::string& type, const OrbitProjection& projection)
		{
			const auto& context = session.context;
			const auto& fit = *context.fitResult;
			const auto& ng = fit.finalNonGrav;
			const auto [filename, names, units] = readable::layout(type, ng);
			const auto file = session.directory / filename;
			if (std::ranges::find(session.report.files, file) != session.report.files.end())
				return;
			const auto& orbit = type == "cartesian" ? *fit.fitEpochOrbit : *fit.orbit;
			auto os = openTextFile(file);
			os.imbue(std::locale::classic());
			os << std::scientific << std::setprecision(16);
			writeReadableHeader(os, session, projection, type);
			if (type == "keplerian" || type == "cometary")
				os << "Elements are instantaneous osculating two-body values.\n\n";
			writeReadableParameters(os, type == "cartesian" ? nullptr : &orbit, projection, names, units);
			if (type == "keplerian") {
				const auto numberRow = [&](const char* label, double value, int digits, const char* unit) {
					os << std::left << std::setw(40) << label << std::right << std::fixed << std::setprecision(digits)
					   << value;
					if (*unit)
						os << ' ' << unit;
					os << '\n';
				};
				os << "Additional orbital quantities:\n";
				const double perihelion = orbit.getPerigee();
				const double aphelion = orbit.getApogee();
				numberRow("Perihelion distance (q):", perihelion, 8, "AU");
				numberRow("Aphelion distance (Q):", aphelion, 8, "AU");
				numberRow("Osculating period (P):", orbit.getOrbitalPeriod(), 4, "days");
				if (const auto tisserand = jupiterTisserandParameter(orbit))
					numberRow("Tisserand parameter (Jupiter, T_J):", *tisserand, 6, "");
				const auto earth = earthOrbitUsefulData(orbit);
				if (earth && earth->nodes) {
					numberRow("Ascending-node radial difference:", earth->nodes->ascendingAu, 8, "AU");
					numberRow("Descending-node radial difference:", earth->nodes->descendingAu, 8, "AU");
				}
				if (earth && std::isfinite(earth->moidAu)) {
					numberRow("Earth MOID:", earth->moidAu, 8, "AU");
					const auto h = session.absoluteMagnitude();
					const auto pha = hazard::classifyPha(
					    !context.cometPhotometry, h.value_or(std::numeric_limits<double>::quiet_NaN()), earth->moidAu);
					if (pha == hazard::PhaStatus::Pha || pha == hazard::PhaStatus::NotPha)
						os << std::left << std::setw(40)
						   << "Potentially hazardous:" << (pha == hazard::PhaStatus::Pha ? "yes" : "no") << '\n';
				}
				const double vinf = hazard::circularEarthVInfinityKmS(orbit);
				if (std::isfinite(vinf)) {
					if (perihelion <= 1.0 && aphelion >= 1.0)
						numberRow("Approximate Earth-relative v-infinity:", vinf, 3, "km/s");
					else
						os << std::left << std::setw(40) << "Approximate Earth-relative v-infinity:"
						   << "not applicable\n";
				}
				if (std::isfinite(fit.uncertainty.orbitQualityU))
					os << std::left << std::setw(40)
					   << "Orbit quality U:" << static_cast<int>(fit.uncertainty.orbitQualityU) << '\n';
			}
			os.close();
			session.report.files.push_back(file);
		}

	}  // namespace

	void writeReadableElements(ExportSession& session)
	{
		if (session.projections().cometary) {
			writeReadableCartesian(session);
			writeReadableOrbit(session, "cometary", session.classical());
		} else {
			writeReadableOrbit(session, "equinoctial", session.equinoctial());
			writeReadableOrbit(session, "keplerian", session.classical());
		}
	}

	void writeReadableCartesian(ExportSession& session)
	{
		writeReadableOrbit(session, "cartesian", session.cartesian());
	}
}  // namespace orbital_core::export_detail
