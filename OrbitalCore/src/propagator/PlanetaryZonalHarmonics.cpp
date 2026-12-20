#include "orbital_core/forces/PlanetaryZonalHarmonics.h"
#include "orbital_core/Constants.h"
#include "orbital_core/PlanetaryBodyMask.h"
#include "orbital_core/Types.h"
#include "orbital_core/hazard/BodyFixedFrame.h"
#include "ZonalHarmonics.h"

#include <array>

namespace orbital_core::forces {
	namespace {
		using hazard::Planet;

		struct PlanetZonalModel {
			Planet planet;
			double gmAu3Day2;
			detail::ZonalParameters zonals;
		};

		constexpr PlanetZonalModel model(Planet planet, double gmKm3S2, double radiusKm, double j2, double j3,
		                                 double j4)
		{
			constexpr double auKm = Constants::AU_IN_METERS / 1000.0;
			constexpr double day = Constants::SECONDS_PER_DAY;
			return {planet, gmKm3S2 * day * day / (auKm * auKm * auKm), {radiusKm / auKm, j2, j3, j4}};
		}

		constexpr std::array models{
		    model(Planet::Mars, 42828.37362069909, 3397.0, 1.95545132e-3, 3.14558811e-5, -1.5369417e-5),
		    model(Planet::Jupiter, 126686534.1960128, 71492.0, 0.014695735, -0.045e-6, -5.866085e-4),
		    model(Planet::Saturn, 37931206.23436167, 60330.0, 0.0162906, 0.0, -0.0009351),
		    model(Planet::Uranus, 5793951.256527211, 25559.0, 3510.7e-6, 0.0, -34.2e-6),
		    model(Planet::Neptune, 6835103.145462294, 24764.0, 3536.3e-6, 0.0, -36.0e-6),
		};
	}  // namespace

	void PlanetaryZonalHarmonics::evaluate(ForceContext& ctx, Vec3D& a, Eigen::Matrix3d& dadr, Eigen::Matrix3d&) const
	{
		if (!ctx.ephemerisSource || !ctx.ephemerisSource->isAvailable())
			return;

		for (const auto& body : models) {
			const auto planet = hazard::toEphemerisPlanet(body.planet);
			if (!(ctx.bodyMask & planetaryBodyMask(planet)))
				continue;

			const Vec3D center =
			    ctx.havePlanets ? ctx.planetPositions[static_cast<std::size_t>(body.planet)]
			                    : ctx.ephemerisSource->getPlanetPositionOffsetMjd(planet, ctx.epochMjd, ctx.offsetDays);
			const Vec3D relative = ctx.R - center;
			const double distance = relative.magnitude();
			if (distance >= Constants::PLANETARY_ZONAL_CUTOFF_AU || distance < 1e-12)
				continue;

			const auto orientation = hazard::bodyFixedTransformMjd(body.planet, ctx.mjd);
			if (!orientation.valid)
				continue;

			Eigen::Matrix3d eclipticToBody;
			for (int i = 0; i < 3; ++i) {
				const auto row = Helpers::ecvToEcl(orientation.equatorialRows[i]);
				eclipticToBody.row(i) << row.x, row.y, row.z;
			}
			const Eigen::Vector3d r = eclipticToBody * Eigen::Vector3d(relative.x, relative.y, relative.z);
			const auto zonals = detail::evaluateZonals(r, body.gmAu3Day2, body.zonals, ctx.computePartials);
			const Eigen::Vector3d acceleration = eclipticToBody.transpose() * zonals.a;
			a.x += acceleration.x();
			a.y += acceleration.y();
			a.z += acceleration.z();
			if (ctx.computePartials)
				dadr += eclipticToBody.transpose() * zonals.dadr * eclipticToBody;
		}
	}
}  // namespace orbital_core::forces
