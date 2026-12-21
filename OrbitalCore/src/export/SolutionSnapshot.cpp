#include "ExportInternal.h"
#include "obs/GaiaSnapshot.h"
#include "orbital_core/Constants.h"
#include "orbital_core/FitPipeline.h"

#include <nlohmann/json.hpp>
#include <algorithm>
#include <iomanip>
#include <iterator>
#include <locale>
#include <stdexcept>
#include <string_view>

namespace orbital_core::export_detail {
	namespace {
		namespace fs = std::filesystem;
		constexpr auto initialFile = "initial_orbit.json";

		std::string utf8Name(const fs::path& path)
		{
			const auto name = path.filename().u8string();
			return {name.begin(), name.end()};
		}

		// QSettings treats commas as list separators and a leading '@' as a type marker.
		std::string iniString(std::string value)
		{
			if (value.find_first_of("\r\n") != std::string::npos)
				throw std::invalid_argument("Invalid line break in solution settings");
			if (value.starts_with('@'))
				value.insert(value.begin(), '@');
			if (!value.starts_with(' ') && !value.ends_with(' ') && value.find_first_of(",;=\"\\") == std::string::npos)
				return value;
			std::ostringstream quoted;
			quoted << std::quoted(value);
			return quoted.str();
		}

		void writeSettings(const fs::path& file, const FitPipelineResult& result)
		{
			const auto& config = result.effectiveConfig;
			const auto& observations = result.observations;
			const auto& forces = config.nbody.forceModel;
			const auto& ng = config.nonGrav;
			auto out = openTextFile(file);
			out.imbue(std::locale::classic());
			out << std::boolalpha;
			if (activeOrbitFileFormat == OrbitFileFormat::Readable) {
				out << "[solution]\nformat=" << readableOrbitFormatVersion << "\n\n";
				if (result.fit.ephemerides) {
					const auto& eph = *result.fit.ephemerides;
					out << "[ephemerides]\n"
					    << "planetaryName=" << iniString(eph.planetaryName) << '\n'
					    << "planetaryFile=" << iniString(eph.planetaryFile) << '\n'
					    << "asteroidFile=" << iniString(eph.asteroidFile) << '\n'
					    << "asteroidUsed=" << eph.asteroidUsed << "\n\n";
				}
				if (observations.gaiaFprResponse) {
					out << "[gaiaFpr]\n"
					    << "source=" << iniString(utf8Name(observations.source)) << '\n'
					    << "sourceSha256=" << obs::snapshotDigest(*observations.sourceBytes) << '\n'
					    << "responseSha256=" << obs::snapshotDigest(*observations.gaiaFprResponse) << '\n'
					    << "radiusSource=" << static_cast<int>(observations.gaiaRadiusSource) << "\n\n";
				}
			}
			out << "[integrator]\n"
			    << "nBodyPropagation=" << config.nbody.enabled << '\n'
			    << "initialStepDays=" << readableNumber(config.nbody.stepSize) << "\n\n"
			    << "[perturbations]\n"
			    << "planetMask=" << config.nbody.planetMask << '\n'
			    << "useSb441=" << config.nbody.useSb441 << '\n'
			    << "targetNaifId=" << config.nbody.targetNaifId << '\n'
			    << "inactiveInteriorMassPolicy=" << static_cast<int>(config.nbody.inactiveInteriorMassPolicy) << "\n\n"
			    << "[forces]\n"
			    << "relativityMode=" << static_cast<int>(forces.relativity) << '\n'
			    << "earthJ2=" << forces.earthJ2 << '\n'
			    << "earthJ3=" << forces.earthJ3 << '\n'
			    << "earthJ4=" << forces.earthJ4 << '\n'
			    << "rotatingEarthPole=" << forces.rotatingEarthPole << "\n\n"
			    << "[non-gravitational]\n"
			    << "enabled=" << ng.enabled << '\n'
			    << "model=" << static_cast<int>(ng.model) << '\n'
			    << "solveMask=" << static_cast<int>(ng.solveMask) << '\n'
			    << "useInitialValues=" << ng.useInitialValues << '\n';
			if (ng.useInitialValues)
				out << "initialA1=" << readableNumber(ng.initialA1) << '\n'
				    << "initialA2=" << readableNumber(ng.initialA2) << '\n'
				    << "initialA3=" << readableNumber(ng.initialA3) << '\n'
				    << "initialDT=" << readableNumber(ng.initialDT) << '\n';
			out << "\n[fit]\n"
			    << "useWeights=" << config.useWeights << '\n'
			    << "observerSigmas=" << config.obsWeighting.useObserverSigmas << '\n'
			    << "timingEnabled=" << config.obsWeighting.timingEnabled() << '\n'
			    << "timingSigmaDefaultSeconds=" << readableNumber(config.obsWeighting.timingSigmaDefaultSeconds) << '\n'
			    << "debiasEnabled=" << (observations.preparation && observations.preparation->debiasRequested) << '\n'
			    << "weightProfile=" << static_cast<int>(config.weightProfile) << '\n'
			    << "sigmaClipEnabled=" << config.sigmaClip.enabled << '\n'
			    << "sigmaClipThreshold=" << readableNumber(config.sigmaClip.thresholdNSigma) << '\n'
			    << "sigmaClipMaxPasses=" << config.sigmaClip.maxPasses << '\n'
			    << "sigmaClipMinObservations=" << config.sigmaClip.minObsKept << '\n';
			if (config.gaiaPhotocenterRadiusKm)
				out << "gaiaPhotocenterRadiusKm=" << readableNumber(*config.gaiaPhotocenterRadiusKm) << '\n';
			out << "\n[photometry]\n"
			    << "asteroidG=" << readableNumber(config.photometry.asteroidG) << '\n'
			    << "cometK1=" << readableNumber(config.photometry.cometK1) << '\n'
			    << "cometK2=" << readableNumber(config.photometry.cometK2) << '\n'
			    << "nuclearPhaseCoefficient=" << readableNumber(config.photometry.cometNuclearPhaseCoefficient) << '\n';
			out.close();
		}

		void writeBytes(const fs::path& path, std::string_view bytes)
		{
			std::ofstream file(path, std::ios::binary);
			file.exceptions(std::ios::failbit | std::ios::badbit);
			file.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
			file.close();
		}

		void writeInitialOrbit(const fs::path& path, const Orbit& orbit)
		{
			const auto r = orbit.getR();
			const auto v = orbit.getV() * Constants::GAUSS_K;
			const nlohmann::ordered_json state{
			    {"epoch", {{"value", orbit.epochMjd()}, {"format", "MJD"}, {"scale", "TDB"}}},
			    {"center", "Sun"},
			    {"frame", "ECLM J2000"},
			    {"position_unit", "AU"},
			    {"velocity_unit", "AU/day"},
			    {"position", {r.x, r.y, r.z}},
			    {"velocity", {v.x, v.y, v.z}}};
			writeBytes(path, state.dump(4) + '\n');
		}

		void validateSourceName(const fs::path& source)
		{
			const auto name = utf8Name(source);
			const auto matches = [&](std::string_view file) {
				return std::ranges::equal(name, file, [](char a, char b) {
					return (a >= 'A' && a <= 'Z' ? a + ('a' - 'A') : a) == (b >= 'A' && b <= 'Z' ? b + ('a' - 'A') : b);
				});
			};
			if (name.empty() || name == "." || name == ".." || matches(".export-pending") ||
			    matches(obs::solutionSettingsFile) || matches(initialFile) || matches(obs::gaiaResponseFile) ||
			    matches(planetocentricFile) || std::ranges::any_of(readableFiles.automatic(), matches))
				throw std::invalid_argument("The observation file name conflicts with a solution file");
		}

		void writeObservations(const ObservationSet& observations, SolutionSnapshot& snapshot, ExportReport& report)
		{
			if (!observations.gaiaFprResponse && obs::ownsSavedGaiaResponse(snapshot.destination))
				snapshot.obsolete.emplace_back(obs::gaiaResponseFile);
			if (observations.source.empty() && !observations.gaiaFprResponse)
				return;
			validateSourceName(observations.source);
			if (!observations.sourceBytes)
				throw std::runtime_error("The original observation data is unavailable");

			const auto name = observations.source.filename();
			const auto target = snapshot.destination / name;
			const auto& bytes = *observations.sourceBytes;
			if (fs::exists(target) && fs::exists(observations.source) && fs::equivalent(target, observations.source)) {
				// A refit must not replace edits made to the saved input since it was loaded.
				std::ifstream file(target, std::ios::binary);
				if (!file ||
				    !std::equal(bytes.begin(), bytes.end(), std::istreambuf_iterator<char>(file),
				                std::istreambuf_iterator<char>()) ||
				    file.bad())
					throw std::runtime_error("The observation file in the solution directory has changed");
			} else {
				writeBytes(snapshot.staging / name, bytes);
			}
			report.files.push_back(target);
			if (observations.gaiaFprResponse) {
				writeBytes(snapshot.staging / obs::gaiaResponseFile, *observations.gaiaFprResponse);
				report.files.push_back(snapshot.staging / obs::gaiaResponseFile);
			}
		}
	}  // namespace

	void writeSolutionSnapshot(const FitPipelineResult& result, SolutionSnapshot& snapshot, ExportReport& report)
	{
		if (activeOrbitFileFormat == OrbitFileFormat::Readable)
			writeObservations(result.observations, snapshot, report);
		writeSettings(snapshot.staging / obs::solutionSettingsFile, result);
		report.files.push_back(snapshot.staging / obs::solutionSettingsFile);
		if (result.initial.supplied) {
			if (!result.initial.orbit)
				throw std::invalid_argument("Missing supplied initial orbit");
			writeInitialOrbit(snapshot.staging / initialFile, *result.initial.orbit);
			report.files.push_back(snapshot.staging / initialFile);
		} else {
			snapshot.obsolete.emplace_back(initialFile);
		}
	}
}  // namespace orbital_core::export_detail
