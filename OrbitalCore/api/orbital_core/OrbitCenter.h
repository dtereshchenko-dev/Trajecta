#pragma once

#include "orbital_core/OrbitProjections.h"
#include "orbital_core/IEphemerisSource.h"
#include "orbital_core/RelativeState.h"

#include <array>
#include <limits>
#include <memory>
#include <optional>
#include <string_view>

namespace orbital_core {
	struct FitPipelineResult;

	// No explicit body means Auto. The fit itself always stays heliocentric.
	using OrbitCenter = std::optional<EphemerisPlanet>;
	inline constexpr std::array orbitCenters{
	    EphemerisPlanet::Sun,    EphemerisPlanet::Mercury, EphemerisPlanet::Venus,   EphemerisPlanet::Earth,
	    EphemerisPlanet::Moon,   EphemerisPlanet::Mars,    EphemerisPlanet::Jupiter, EphemerisPlanet::Saturn,
	    EphemerisPlanet::Uranus, EphemerisPlanet::Neptune, EphemerisPlanet::Pluto};

	[[nodiscard]] ORBITAL_CORE_API std::string_view orbitCenterName(EphemerisPlanet body);

	struct OrbitQuantity {
		double value{std::numeric_limits<double>::quiet_NaN()};
		double sigma{std::numeric_limits<double>::quiet_NaN()};
	};

	// State at the fit epoch, relative to the same DE origin as the output elements.
	struct PlanetocentricState {
		double epochMjd;
		std::array<OrbitQuantity, 6> components;
		FitParameterCovariance covariance;
	};

	// Display-epoch ECLM J2000. Distances in km, speeds km/s, angles deg, times days.
	// Matrices follow displayed units, followed by all fitted force parameters.
	// Empty if the covariance or the coordinate Jacobian is unavailable.
	// Not an Orbit: its state must never be supplied to a heliocentric propagator.
	struct PlanetocentricOrbit {
		EphemerisPlanet body;
		double epochMjd;
		double gmKm3PerS2;
		RelativeState dynamics;
		std::optional<PlanetocentricState> fitState;
		OrbitQuantity a, e, inclination, node, periapsis, meanAnomaly, trueAnomaly;
		OrbitQuantity q, apocenter, inverseA, period, meanMotion;
		std::optional<std::array<OrbitQuantity, 6>> equinoctial;
		FitParameterCovariance classicalCovariance;  // (a,e,i,Omega,omega,M) or (q,e,i,Omega,omega,nu)
		FitParameterCovariance equinoctialCovariance;

		[[nodiscard]] ORBITAL_CORE_API std::string_view origin() const;
		[[nodiscard]] ORBITAL_CORE_API bool usePeriapsis() const;
	};

	struct OrbitView {
		OrbitCenter requested;
		std::optional<PlanetocentricOrbit> relative;
		std::shared_ptr<const OrbitProjections> heliocentric;

		[[nodiscard]] ORBITAL_CORE_API OrbitView withCenter(const FitPipelineResult& result, OrbitCenter center) const;

		[[nodiscard]] EphemerisPlanet center() const { return relative ? relative->body : EphemerisPlanet::Sun; }
	};

	// Auto falls back to the Sun without DE coverage; a forced center must be available.
	[[nodiscard]] ORBITAL_CORE_API OrbitView makeOrbitView(const FitPipelineResult& result, OrbitCenter requested = {});
}  // namespace orbital_core
