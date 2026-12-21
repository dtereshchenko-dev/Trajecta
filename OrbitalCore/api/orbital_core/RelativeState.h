#pragma once

#include "orbital_core/Constants.h"
#include "orbital_core/Vec3D.h"
#include <string_view>

namespace orbital_core {
	// Geometric, inertial state at one epoch. Negative energy alone is not a capture interval.
	struct RelativeState {
		Vec3D positionAu;
		Vec3D velocityAuPerDay;
		double distanceAu{};
		double hillRadiusAu{};
		double specificEnergyAu2PerDay2{};

		[[nodiscard]] double energyKm2PerS2() const noexcept
		{
			constexpr double speed = Constants::AU_IN_METERS / 1000 / Constants::SECONDS_PER_DAY;
			return specificEnergyAu2PerDay2 * (speed * speed);
		}

		[[nodiscard]] double hillRadiusKm() const noexcept { return hillRadiusAu * (Constants::AU_IN_METERS / 1000); }

		[[nodiscard]] double hillRatio() const noexcept { return distanceAu / hillRadiusAu; }

		[[nodiscard]] std::string_view bindingStatus() const noexcept
		{
			return specificEnergyAu2PerDay2 < 0 ? "Bound" : specificEnergyAu2PerDay2 > 0 ? "Unbound" : "Parabolic";
		}
	};
}  // namespace orbital_core
