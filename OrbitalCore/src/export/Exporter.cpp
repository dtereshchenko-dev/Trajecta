#include "ExportInternal.h"
#include "orbital_core/FitPipeline.h"
#include "EnvironmentVariable.h"
#include <cstdint>
#include "orbital_core/CometaryCoordinates.h"
#include "orbital_core/Types.h"
#include <algorithm>
#include <chrono>
#include <ctime>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <system_error>

namespace orbital_core::export_detail {
	[[nodiscard]] std::string localDateStamp()
	{
		const auto now = std::chrono::system_clock::now();
		const std::time_t tt = std::chrono::system_clock::to_time_t(now);
		std::tm local{};
#ifdef _WIN32
		localtime_s(&local, &tt);
#else
		localtime_r(&tt, &local);
#endif

		std::ostringstream os;
		os << std::put_time(&local, "%Y-%m-%d");
		return os.str();
	}

	[[nodiscard]] std::string sanitizePathPart(std::string text)
	{
		if (text.empty())
			return "object";

		for (char& ch : text) {
			const unsigned char uch = static_cast<unsigned char>(ch);
			if (uch < 32 || ch == '<' || ch == '>' || ch == ':' || ch == '"' || ch == '/' || ch == '\\' || ch == '|' ||
			    ch == '?' || ch == '*') {
				ch = '_';
			}
		}

		while (!text.empty() && (text.back() == ' ' || text.back() == '.'))
			text.pop_back();
		while (!text.empty() && text.front() == ' ')
			text.erase(text.begin());

		return text.empty() ? std::string("object") : text;
	}

	[[nodiscard]] std::filesystem::path appendWorkDirectory(std::filesystem::path root)
	{
		if (root.filename() == "work")
			return root;
		return root / "work";
	}

	[[nodiscard]] std::filesystem::path localAppDataWorkDirectory()
	{
#ifdef _WIN32
		if (const auto localAppData = environmentVariable(L"LOCALAPPDATA"); localAppData && !localAppData->empty()) {
			return std::filesystem::path(*localAppData) / "Trajecta" / "work";
		}
		const auto home = environmentVariable(L"HOME");
#elif defined(__linux__)
		if (const auto data = environmentVariable("XDG_DATA_HOME"); data && !data->empty()) {
			return std::filesystem::path(*data) / "Trajecta" / "work";
		}
		const auto home = environmentVariable("HOME");
#else
		const auto home = environmentVariable("HOME");
#endif
		if (home && !home->empty()) {
			return std::filesystem::path(*home) / ".local" / "share" / "Trajecta" / "work";
		}
		return {};
	}

	[[nodiscard]] bool ensureDirectory(const std::filesystem::path& dir, std::error_code& ec)
	{
		ec.clear();
		std::filesystem::create_directories(dir, ec);
		if (ec)
			return false;

		std::error_code existsEc;
		return std::filesystem::is_directory(dir, existsEc) && !existsEc;
	}

	[[nodiscard]] std::filesystem::path resolveBaseDirectory(const ExportContext& context)
	{
#if defined(__linux__)
		if (context.rootDirectory.empty()) {
			const auto data = localAppDataWorkDirectory();
			if (!data.empty())
				return data;
		}
#endif
		std::filesystem::path root = context.rootDirectory.empty() ? getExecutableDir() : context.rootDirectory;
		if (root.empty())
			throw std::runtime_error("Exporter root directory is empty");

		return appendWorkDirectory(std::move(root));
	}

	[[nodiscard]] std::filesystem::path resolveDirectory(const ExportContext& context)
	{
		const std::filesystem::path leaf =
		    std::filesystem::path(localDateStamp()) / sanitizePathPart(context.objectName);

		const std::filesystem::path primary = resolveBaseDirectory(context);
		std::error_code primaryEc;
		const std::filesystem::path primaryDir = primary / leaf;
		if (ensureDirectory(primaryDir, primaryEc))
			return primaryDir;

		const std::filesystem::path fallback = localAppDataWorkDirectory();
		std::error_code fallbackEc;
		if (!fallback.empty() && fallback != primary) {
			const std::filesystem::path fallbackDir = fallback / leaf;
			if (ensureDirectory(fallbackDir, fallbackEc))
				return fallbackDir;
		}

		std::ostringstream os;
		os << "failed to create export directory: " << primaryDir.string();
		if (primaryEc)
			os << " (" << primaryEc.message() << ')';
		if (!fallback.empty()) {
			os << "; fallback failed: " << (fallback / leaf).string();
			if (fallbackEc)
				os << " (" << fallbackEc.message() << ')';
		}
		throw std::runtime_error(os.str());
	}

	void requireFit(const ExportContext& context)
	{
		if (!context.fitResult)
			throw std::invalid_argument("Exporter requires FitResult");
	}

	[[nodiscard]] std::ofstream openTextFile(const std::filesystem::path& file)
	{
		std::ofstream os(file, std::ios::out | std::ios::trunc);
		if (!os)
			throw std::runtime_error("failed to open export file: " + file.string());
		os.exceptions(std::ios::failbit | std::ios::badbit);
		os << std::setprecision(17);
		return os;
	}

	template <class Matrix>
	void writeMatrix(std::ostream& os, const char* label, const Matrix& matrix)
	{
		os << '[' << label << "]\n";
		os << "rows " << matrix.rows() << " cols " << matrix.cols() << '\n';
		for (Eigen::Index r = 0; r < matrix.rows(); ++r) {
			for (Eigen::Index c = 0; c < matrix.cols(); ++c) {
				if (c > 0)
					os << ' ';
				os << matrix(r, c);
			}
			os << '\n';
		}
		os << '\n';
	}

	void writeNonGrav(std::ostream& os, const NonGravModel& ng)
	{
		os << "[non_grav]\n";
		os << "enabled " << (ng.enabled() ? 1 : 0) << '\n';
		os << "model " << static_cast<int>(ng.model()) << '\n';
		os << "fit_mask " << static_cast<int>(static_cast<std::uint8_t>(ng.fitParameterMask())) << '\n';
		os << "A1_au_day2 " << ng.A1() << '\n';
		os << "A2_au_day2 " << ng.A2() << '\n';
		os << "A3_au_day2 " << ng.A3() << '\n';
		os << "DT_day " << ng.DT() << "\n\n";
	}

	void writeSummary(ExportSession& session)
	{
		const auto& context = session.context;
		const auto file = session.directory / fitSummaryFile;
		auto os = openTextFile(file);
		const FitResult& fit = *context.fitResult;

		os << "object " << sanitizePathPart(context.objectName) << '\n';
		os << "generated_local_date " << localDateStamp() << '\n';
		os << "converged " << (fit.converged ? 1 : 0) << '\n';
		os << "cancelled " << (fit.cancelled ? 1 : 0) << '\n';
		os << "iterations " << fit.iterations << '\n';
		os << "cost " << fit.cost << '\n';
		os << "rms_arcsec " << fit.residuals.rms() << '\n';
		os << "residual_rows " << fit.residuals.count() << '\n';
		os << "input_observations " << context.observations.size() << '\n';
		os << "kept_observations " << fit.keptObsIndices.size() << '\n';
		os << "sigma_clip_passes " << fit.sigmaClipPassesRun << '\n';
		os << "sigma_clip_rejected " << fit.sigmaClipRejected << '\n';
		os << "covariance_objective_scale " << fit.uncertainty.covarianceObjectiveScale << "\n\n";
		if (context.nominalEarthEntry) {
			const auto& nominal = *context.nominalEarthEntry;
			const auto precision = os.precision();
			os << "[nominal_earth_entry]\n"
			   << std::setprecision(15) << "altitude_km " << nominal.altitudeKm << '\n'
			   << "epoch_mjd_tdb " << nominal.crossing.mjdTdb << '\n'
			   << "latitude_deg " << nominal.crossing.latitudeDeg << '\n'
			   << "longitude_deg " << nominal.crossing.longitudeDeg << "\n\n";
			os.precision(precision);
		}
		if (!context.nominalEarthEntryError.empty())
			os << "nominal_earth_entry_error " << context.nominalEarthEntryError << "\n\n";
		if (context.cometPhotometry) {
			const auto& photometry = session.comet();
			os << "[photometry_comet]\n";
			if (photometry.total.absoluteMagnitude)
				os << "M1 " << *photometry.total.absoluteMagnitude << '\n';
			if (photometry.nuclear.absoluteMagnitude)
				os << "M2 " << *photometry.nuclear.absoluteMagnitude << '\n';
			os << "K1_fixed " << photometry.total.slope << '\n'
			   << "K2_fixed " << photometry.nuclear.slope << '\n'
			   << "PHCOF_fixed_mag_per_degree " << photometry.nuclear.phaseCoefficient << '\n'
			   << "total_observations " << photometry.total.count << '\n'
			   << "nuclear_observations " << photometry.nuclear.count << '\n'
			   << "unknown_type_observations " << photometry.unknownTypeCount << "\n\n";
		} else {
			const auto& photometry = session.asteroid();
			os << "[photometry_asteroid]\n";
			if (photometry.absoluteMagnitude)
				os << "H " << *photometry.absoluteMagnitude << '\n';
			os << "G_fixed " << context.photometry.asteroidG << '\n' << "observations " << photometry.count << "\n\n";
		}

		writeNonGrav(os, fit.finalNonGrav);
		os.close();
		session.report.files.push_back(file);
	}

	void writeCovariance(ExportSession& session)
	{
		const auto& context = session.context;
		const auto file = session.directory / covarianceFile;
		auto os = openTextFile(file);
		const auto& unc = context.fitResult->uncertainty;

		os << "has_element_covariance " << (unc.hasElementCovariance ? 1 : 0) << '\n';
		os << "covariance_objective_scale " << unc.covarianceObjectiveScale << "\n\n";

		writeMatrix(os, "element_covariance_a_e_i_node_peri_nu", unc.elementCovariance);
		writeMatrix(os, "cartesian_state_covariance_fit_epoch_R_AU_V_AU_day", unc.cartesianStateCovariance);
		writeMatrix(os, "cartesian_state_covariance_formal_fit_epoch_R_AU_V_AU_day",
		            unc.cartesianStateCovarianceFormal);
		writeMatrix(os, "fit_parameter_covariance", unc.fitParameterCovariance);
		writeMatrix(os, "fit_parameter_covariance_formal", unc.fitParameterCovarianceFormal);

		if (unc.cometaryElementCovariance) {
			const auto& cot = *unc.cometaryElementCovariance;
			os << "cometary_element_covariance_epoch_jd_tdb " << cot.epochJdTdb << '\n';
			os << "cometary_element_covariance_units AU 1 rad rad rad rad\n\n";
			writeMatrix(os, "cometary_element_covariance_q_e_i_node_peri_nu", cot.covariance);
			writeMatrix(os, "cometary_element_covariance_formal_q_e_i_node_peri_nu", cot.formalCovariance);
		}

		os.close();
		session.report.files.push_back(file);
	}

	[[nodiscard]] bool includesAll(std::span<const ExportProduct> products)
	{
		return std::find(products.begin(), products.end(), ExportProduct::All) != products.end();
	}

}  // namespace orbital_core::export_detail

namespace orbital_core {
	using namespace export_detail;

	ExportContext ExportContext::fromFit(const FitPipelineResult& result)
	{
		const auto& observations = result.observations;
		const auto& config = result.effectiveConfig;
		ExportContext context;
		context.objectName =
		    observations.objectName.empty() ? observations.source.stem().string() : observations.objectName;
		context.fitResult = &result.fit;
		context.observations = observations.all;
		context.weightProfile = config.weightProfile;
		context.useWeights = config.useWeights;
		context.cometPhotometry = result.usesCometPhotometry();
		context.photometry = config.photometry;
		context.gaiaPhotocenterRadiusKm = config.gaiaPhotocenterRadiusKm;
		context.nominalEarthEntry = result.nominalEarthEntry ? &*result.nominalEarthEntry : nullptr;
		context.nominalEarthEntryError = result.nominalEarthEntryError;
		return context;
	}

	ExportReport Exporter::save(const ExportContext& context, std::initializer_list<ExportProduct> products)
	{
		return save(context, std::span<const ExportProduct>(products.begin(), products.size()));
	}

	static void writeProducts(ExportSession& session, std::span<const ExportProduct> products)
	{
		const bool readable = session.context.format == OrbitFileFormat::Readable;
		for (const ExportProduct product : products) {
			switch (product) {
				case ExportProduct::FitSummary:
					writeSummary(session);
					break;
				case ExportProduct::OrbitElements:
					if (readable)
						writeReadableElements(session);
					else
						writeOefElements(session);
					break;
				case ExportProduct::StateVectors:
					if (readable)
						writeReadableCartesian(session);
					else
						writeCartesianOef(session);
					break;
				case ExportProduct::Covariance:
					writeCovariance(session);
					break;
				case ExportProduct::Residuals:
				case ExportProduct::Observations:
					writeResiduals(session);
					break;
				case ExportProduct::All:
					break;
			}
		}
	}

	static ExportReport saveReports(const ExportContext& context, const FitPipelineResult* result = nullptr,
	                                std::stop_token cancel = {}, const std::optional<OrbitView>& view = std::nullopt)
	{
		requireFit(context);
		return saveBatch(resolveDirectory(context), [&](SolutionSnapshot& snapshot, ExportReport& report) {
			constexpr std::array products{ExportProduct::OrbitElements, ExportProduct::StateVectors,
			                              ExportProduct::Residuals};
			ExportSession session(context, snapshot.staging, report, view ? view->heliocentric : nullptr);
			writeProducts(session, products);
			if (context.nominalEarthEntry || !context.nominalEarthEntryError.empty())
				writeSummary(session);

			for (const char* name : orbitFiles(context.format).automatic()) {
				if (std::ranges::find(report.files, snapshot.staging / name) == report.files.end())
					snapshot.obsolete.emplace_back(name);
			}
			if (result)
				writeSolutionSnapshot(*result, snapshot, report);
			if (context.format == OrbitFileFormat::Readable)
				writePlanetocentricReport(session, snapshot, view ? &*view : nullptr);
			if (cancel.stop_requested())
				throw std::runtime_error("Cancelled");
		});
	}

	ExportReport Exporter::saveSolution(const FitPipelineResult& result, std::stop_token cancel,
	                                    const std::filesystem::path& rootDirectory,
	                                    const std::optional<OrbitView>& view)
	{
		auto context = ExportContext::fromFit(result);
		context.rootDirectory = rootDirectory;
		if (view && view->heliocentric && !view->heliocentric->matches(result.fit))
			throw std::invalid_argument("Orbit view belongs to a different fit");
		if (!view && context.format == OrbitFileFormat::Readable)
			return saveReports(context, &result, cancel, makeOrbitView(result));
		return saveReports(context, &result, cancel, view);
	}

	ExportReport Exporter::save(const ExportContext& context, std::span<const ExportProduct> products)
	{
		if (includesAll(products))
			return saveReports(context);
		requireFit(context);
		// Explicit products are independent: an unsupported OEF chart may still yield a usable Cartesian state.
		ExportReport report{resolveDirectory(context), {}};
		ExportSession session(context, report.directory, report);
		writeProducts(session, products);
		return report;
	}

}  // namespace orbital_core
