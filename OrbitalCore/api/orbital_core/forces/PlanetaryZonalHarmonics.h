#pragma once

#include "IForceModel.h"
#include "orbital_core/OrbitalCoreExport.h"

namespace orbital_core::forces {
	// Mars through Neptune, centered on the same DE system barycenters as the point masses.
	// Unnormalized J2-J4 and matching radii: Find_Orb runge.cpp. Planet-only GM: NAIF
	// gm_de440.tpc (xx9), except for the existing Jupiter/Juno gravity solution.
	class PlanetaryZonalHarmonics {
	   public:
		ORBITAL_CORE_API void evaluate(ForceContext& ctx, Vec3D& a, Eigen::Matrix3d& dadr, Eigen::Matrix3d& dadv) const;

		[[nodiscard]] std::string_view name() const noexcept { return "PlanetaryZonalHarmonics"; }
	};

	static_assert(ForceModel<PlanetaryZonalHarmonics>);
}  // namespace orbital_core::forces
