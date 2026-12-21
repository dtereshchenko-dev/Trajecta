#pragma once

#include "orbital_core/AstrometricWeights.h"
#include "orbital_core/FitResult.h"
#include "orbital_core/FitConfig.h"
#include "orbital_core/ObsNode.h"
#include "orbital_core/OrbitalCoreExport.h"
#include "orbital_core/OrbitFileFormat.h"
#include "orbital_core/OrbitCenter.h"

#include <filesystem>
#include <initializer_list>
#include <optional>
#include <span>
#include <stop_token>
#include <string>
#include <vector>

namespace orbital_core {
	struct NominalEarthEntry;
	struct FitPipelineResult;

	enum class ExportProduct { FitSummary, OrbitElements, StateVectors, Covariance, Residuals, Observations, All };

	struct ExportContext {
		std::string objectName;
		const FitResult* fitResult{nullptr};
		std::span<const ObsNode> observations{};
		AstrometricWeightProfile weightProfile{AstrometricWeightProfile::Vfcc17};
		bool useWeights{true};
		bool cometPhotometry{false};
		PhotometryOptions photometry;
		std::filesystem::path rootDirectory{};
		std::optional<double> gaiaPhotocenterRadiusKm;
		const NominalEarthEntry* nominalEarthEntry{nullptr};
		std::string nominalEarthEntryError;
		OrbitFileFormat format{activeOrbitFileFormat};

		// Borrows the fit and observation storage until save() returns.
		[[nodiscard]] static ORBITAL_CORE_API ExportContext fromFit(const FitPipelineResult& result);
	};

	struct ExportReport {
		std::filesystem::path directory;
		std::vector<std::filesystem::path> files;
	};

	class ORBITAL_CORE_API Exporter final {
	   public:
		// Publish the reports, original inputs and effective settings as one batch.
		[[nodiscard]] static ExportReport saveSolution(const FitPipelineResult& result, std::stop_token cancel = {},
		                                               const std::filesystem::path& rootDirectory = {},
		                                               const std::optional<OrbitView>& view = std::nullopt);

		// Replacing the displayed center does not rewrite the fit or the inputs.
		static void updateOrbitView(const FitPipelineResult& result, const std::filesystem::path& directory,
		                            const OrbitView& view);

		// Report-only exports, including archives without the original observations.
		[[nodiscard]] static ExportReport save(const ExportContext& context,
		                                       std::initializer_list<ExportProduct> products);

		[[nodiscard]] static ExportReport save(const ExportContext& context, std::span<const ExportProduct> products);
	};

}  // namespace orbital_core
