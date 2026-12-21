#pragma once

#include "orbital_core/DE440Source.h"
#include "orbital_core/RelativeState.h"

namespace orbital_core::detail {
	// The primary for the instantaneous Hill radius and rotating axes is Earth for
	// the Moon, the Sun for all other centers. Both GMs come from the same kernel.
	struct RelativeGeometry {
		double gm;
		double hillFactor;

		RelativeGeometry(const DE440Source& de, EphemerisPlanet center);

		[[nodiscard]] RelativeState state(const Vec3D& r, const Vec3D& v, const Vec3D& centerR, const Vec3D& centerV,
		                                  const Vec3D& primaryToCenter) const;
	};
}  // namespace orbital_core::detail
