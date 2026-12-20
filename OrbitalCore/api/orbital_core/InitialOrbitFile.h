#pragma once
#include "orbital_core/Orbit.h"
#include "orbital_core/OrbitalCoreExport.h"
#include <filesystem>
#include <stdexcept>

namespace orbital_core {
	class ORBITAL_CORE_API InitialOrbitEphemerisError : public std::runtime_error {
	   public:
		using std::runtime_error::runtime_error;
	};

	// Convert a Sun- or Earth-centered J2000 state to a heliocentric orbit.
	[[nodiscard]] ORBITAL_CORE_API Orbit_p readInitialOrbitFile(const std::filesystem::path& path);
	// Missing or invalid sidecars fall back to IOD. Missing Earth ephemerides are reported.
	[[nodiscard]] ORBITAL_CORE_API Orbit_p
	readInitialOrbitForObservations(const std::filesystem::path& observationsPath);
}  // namespace orbital_core
