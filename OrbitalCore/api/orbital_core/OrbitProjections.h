#pragma once

#include "orbital_core/uncertainty/CovarianceDiagnostics.h"

namespace orbital_core {

	// Display units: AU, AU/day and degrees. Fitted A/DT columns follow
	// the six coordinates in physical units. An empty covariance never
	// invalidates the nominal values; unavailable sigmas are NaN.
	struct OrbitProjection {
		double epochMjdTdb{};
		Eigen::VectorXd values;
		FitParameterCovariance covariance;
		Eigen::VectorXd sigmas;
		std::optional<uncertainty::CovarianceSpectrum> spectrum;

		[[nodiscard]] bool available() const noexcept { return values.size() >= 6; }

		[[nodiscard]] bool hasCovariance() const noexcept { return covariance.size() != 0; }
	};

	// One snapshot per published solution. Cartesian is at the fit epoch;
	// classical (a,e,i,Omega,omega,M or q,e,i,Omega,omega,nu) and equinoctial
	// elements use the output epoch. The EQU spectrum and OEF scaling need
	// the native radian matrix, not a round trip through degrees.
	struct OrbitProjections {
		OrbitProjection cartesian;
		OrbitProjection classical;
		OrbitProjection equinoctial;
		FitParameterCovariance equinoctialCovarianceRadians;
		std::optional<uncertainty::CovarianceSpectrum> equinoctialSpectrumRadians;
		bool cometary{};

		// Capture the inputs by value: FitResult can mutate the original orbits in place.
		OrbitEstimate output;
		std::shared_ptr<const Orbit> fitOrbit;
		NonGravModel nonGrav;
		[[nodiscard]] ORBITAL_CORE_API bool matchesModel(const NonGravModel& model) const;
		[[nodiscard]] ORBITAL_CORE_API bool matches(const FitResult& fit) const;
	};

	[[nodiscard]] ORBITAL_CORE_API OrbitProjections projectOrbit(const FitResult& fit);

}  // namespace orbital_core
