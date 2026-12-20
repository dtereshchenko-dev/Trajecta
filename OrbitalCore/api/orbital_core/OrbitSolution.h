#pragma once

#include "orbital_core/FitResult.h"
#include <filesystem>
#include <optional>
#include <string>

namespace orbital_core {

	struct CometPhotometry {
		std::optional<double> totalAbsoluteMagnitude;
		std::optional<double> nuclearAbsoluteMagnitude;
		std::optional<double> totalPhotometricSigma;
		std::optional<double> nuclearPhotometricSigma;
		std::optional<double> totalOrbitSigma;
		std::optional<double> nuclearOrbitSigma;
		double k1{10.0};
		double k2{10.0};
		double nuclearPhaseCoefficient{0.0};
	};

	struct OrbitSolution {
		std::string objectName;
		Orbit nominal;
		// Already scaled, physical layout [R AU, V AU/day, fitted non-grav].
		FitParameterCovariance covariance;
		NonGravModel nonGrav;
		std::optional<double> absoluteMagnitude;
		double slopeG{0.15};
		std::optional<CometPhotometry> cometPhotometry;
	};

	// Reads the active readable format or a legacy OEF2.0/OC-OEF1.0 solution.
	// A directory selects the active Cartesian file, falling back to a legacy archive.
	// Epochs are converted to model TDB. Unsupported models/frames and incomplete
	// matrices fail explicitly; sidecars are not read.
	// No fitting, covariance rescaling or repair is performed.
	[[nodiscard]] ORBITAL_CORE_API OrbitSolution loadOrbitSolution(const std::filesystem::path& directory);

}  // namespace orbital_core
