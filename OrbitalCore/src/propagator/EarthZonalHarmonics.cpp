#include "orbital_core/forces/EarthZonalHarmonics.h"
#include "orbital_core/TimeScale.h"
#include "orbital_core/Types.h"
#include "earth_orientation/EarthOrientation.h"
#include "earth_orientation/EarthPck.h"
#include "earth_orientation/EarthRotation.h"
#include "ZonalHarmonics.h"
#include <Eigen/Geometry>

namespace orbital_core::forces::detail {
	// DE440 reference radius and coefficients form one gravity model.
	inline constexpr ZonalParameters kDE440EarthZonals{6378.1366 / 149597870.7, 1.08262539e-3, -2.532410e-6,
	                                                   -1.619898e-6};

	inline constexpr double kDE440EarthGm = 8.9970113929473466e-10 * (81.300568221497215 / (1.0 + 81.300568221497215));
}  // namespace orbital_core::forces::detail

namespace orbital_core::forces {
	void EarthZonalHarmonics::evaluate(ForceContext& ctx, Vec3D& a, Eigen::Matrix3d& dadr, Eigen::Matrix3d&) const
	{
		constexpr uint16_t kEarthBodyMask = static_cast<uint16_t>(1u << 2);
		if (!ctx.forceModel.earthJ2 && !ctx.forceModel.earthJ3 && !ctx.forceModel.earthJ4)
			return;

		if ((ctx.bodyMask & kEarthBodyMask) == 0 || !ctx.ephemerisSource || !ctx.ephemerisSource->isAvailable())
			return;

		const Vec3D rEarth = ctx.havePlanets
		                         ? ctx.planetPositions[2]
		                         : ctx.ephemerisSource->getPlanetPositionMjd(EphemerisPlanet::Earth, ctx.mjd);

		const Vec3D dGeoEcl = ctx.R - rEarth;
		const double rGeo = dGeoEcl.magnitude();
		if (rGeo >= Constants::EARTH_LOCAL_DYNAMICS_AU || rGeo < 1e-12)
			return;

		Eigen::Matrix3d rot;
		if (ctx.forceModel.rotatingEarthPole) {
			rot = equatorialToEclipticAtMjd(ctx.mjd);
		} else {
			const Vec3D pole = Helpers::ecvToEcl(Vec3D(0.0, 0.0, 1.0));
			const Eigen::Vector3d z = Eigen::Vector3d(pole.x, pole.y, pole.z).normalized();
			const Eigen::Vector3d x = (Eigen::Vector3d::UnitX() - z.x() * z).normalized();
			rot.col(0) = x;
			rot.col(1) = z.cross(x);
			rot.col(2) = z;
		}
		const Eigen::Vector3d rEq = rot.transpose() * Eigen::Vector3d(dGeoEcl.x, dGeoEcl.y, dGeoEcl.z);

		const double gm = ctx.earthGm > 0.0 ? ctx.earthGm : detail::kDE440EarthGm;
		auto parameters = detail::kDE440EarthZonals;
		if (!ctx.forceModel.earthJ2)
			parameters.j2 = 0.0;
		if (!ctx.forceModel.earthJ3)
			parameters.j3 = 0.0;
		if (!ctx.forceModel.earthJ4)
			parameters.j4 = 0.0;
		const auto zonals = detail::evaluateZonals(rEq, gm, parameters, ctx.computePartials);

		const Eigen::Vector3d aEcl = rot * zonals.a;

		a.x += aEcl.x();
		a.y += aEcl.y();
		a.z += aEcl.z();

		if (ctx.computePartials)
			dadr += rot * zonals.dadr * rot.transpose();
	}

	Eigen::Matrix3d EarthZonalHarmonics::equatorialToEclipticAtMjd(double mjdTdb) noexcept
	{
		thread_local bool cached = false;
		thread_local double cachedMjd = 0.0;
		thread_local Eigen::Matrix3d rotation;
		if (!cached || mjdTdb != cachedMjd) {
			Vec3D poleEq;
			bool pckAvailable = false;
			try {
				pckAvailable = earthPckPole(mjdTdb, poleEq);
			} catch (...) {
				pckAvailable = false;
			}
			if (!pckAvailable) {
				const double mjdTt = time::fromMjdTdb(mjdTdb, time::Scale::TT);
				const auto eop = earthOrientation().lookupMjdTt(mjdTt);
				poleEq = EarthRotation::WithEop::poleEquatorialMjd(mjdTt, eop);
			}
			const Vec3D pole = Helpers::ecvToEcl(poleEq);
			const Eigen::Vector3d z = Eigen::Vector3d(pole.x, pole.y, pole.z).normalized();
			const Eigen::Vector3d x = (Eigen::Vector3d::UnitX() - z.x() * z).normalized();
			rotation.col(0) = x;
			rotation.col(1) = z.cross(x);
			rotation.col(2) = z;
			cachedMjd = mjdTdb;
			cached = true;
		}
		return rotation;
	}
}  // namespace orbital_core::forces
