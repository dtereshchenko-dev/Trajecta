#pragma once

#include "orbital_core/Orbit.h"
#include <QString>
#include <stdexcept>

class InitialOrbitEphemerisError : public std::runtime_error {
   public:
	using std::runtime_error::runtime_error;
};

// Converts a Sun- or Earth-centered J2000 state to a heliocentric orbit.
[[nodiscard]] Orbit_p readInitialOrbitFile(const QString& path);
[[nodiscard]] Orbit_p readInitialOrbitForObservations(const QString& observationsPath);
