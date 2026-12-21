#pragma once
#include <filesystem>
#include <string>
#include <string_view>

namespace orbital_core {
	struct ObservationSet;

	namespace obs {
		inline constexpr auto gaiaResponseFile = "gaia_fpr.json";
		inline constexpr auto solutionSettingsFile = "Trajecta.ini";
		[[nodiscard]] std::string snapshotDigest(std::string_view bytes);
		[[nodiscard]] bool ownsSavedGaiaResponse(const std::filesystem::path& directory);
		[[nodiscard]] std::string readGaiaResponseFile(const std::filesystem::path& file);
		void restoreGaiaSnapshot(ObservationSet& observations);
	}  // namespace obs
}  // namespace orbital_core
