#include <gtest/gtest.h>

#include "orbital_core/Constants.h"
#include "orbital_core/DE440Source.h"
#include "orbital_core/PlanetaryBodyMask.h"
#include "orbital_core/Types.h"
#include "orbital_core/forces/PlanetaryZonalHarmonics.h"
#include "orbital_core/hazard/BodyFixedFrame.h"
#include "NBodyPropagator.h"

#include <cmath>
#include <ostream>

namespace {
	using orbital_core::hazard::Planet;

	struct Reference {
		Planet planet;
		double gmKm3S2;
		double radiusKm;
		double j2, j3, j4;
	};

	void PrintTo(const Reference& body, std::ostream* out) { *out << longLabel(body.planet); }

	class PlanetaryZonalHarmonicsTest : public ::testing::TestWithParam<Reference> {
	   protected:
		void SetUp() override
		{
			if (!ephemeris.isAvailable())
				GTEST_SKIP() << "Planetary ephemeris unavailable";
			setDefaultEphemerisSource(&ephemeris);
		}

		void TearDown() override { setDefaultEphemerisSource(previous); }

		orbital_core::forces::ForceContext context()
		{
			orbital_core::forces::ForceContext ctx{};
			ctx.setEpochMjd(60000.0);
			ctx.ephemerisSource = &ephemeris;
			ctx.havePlanets = true;
			ctx.bodyMask = orbital_core::planetaryBodyMask(toEphemerisPlanet(GetParam().planet));
			ctx.R = Vec3D(5.0, -3.4, 4.0) * (GetParam().radiusKm / 149597870.7);
			return ctx;
		}

		IEphemerisSource* previous = getDefaultEphemerisSource();
		DE440Source ephemeris;
	};

	INSTANTIATE_TEST_SUITE_P(
	    Planets, PlanetaryZonalHarmonicsTest,
	    ::testing::Values(Reference{Planet::Mars, 4.282837362069909e4, 3397, 1.95545132e-3, 3.14558811e-5,
	                                -1.5369417e-5},
	                      Reference{Planet::Jupiter, 1.266865341960128e8, 71492, 0.014695735, -0.045e-6, -5.866085e-4},
	                      Reference{Planet::Saturn, 3.793120623436167e7, 60330, 0.0162906, 0, -0.0009351},
	                      Reference{Planet::Uranus, 5.793951256527211e6, 25559, 0.0035107, 0, -0.0000342},
	                      Reference{Planet::Neptune, 6.835103145462294e6, 24764, 0.0035363, 0, -0.000036}),
	    ::testing::PrintToStringParamName());

	Eigen::Vector3d jupiterPole(double mjd)
	{
		const double t = (mjd - 51544.5) / 36525.0;
		const double phase[][2] = {{99.360714, 4850.4046},
		                           {175.895369, 1191.9605},
		                           {300.323162, 262.5475},
		                           {114.012305, 6070.2476},
		                           {49.511251, 64.3}};
		const double raTerms[] = {0.000117, 0.000938, 0.001432, 0.000030, 0.002150};
		const double decTerms[] = {0.000050, 0.000404, 0.000617, -0.000013, 0.000926};
		double ra = 268.056595 - 0.006499 * t, dec = 64.495303 + 0.002413 * t;
		for (int i = 0; i < 5; ++i) {
			const double angle = (phase[i][0] + phase[i][1] * t) * Constants::DEG_TO_RAD;
			ra += raTerms[i] * std::sin(angle);
			dec += decTerms[i] * std::cos(angle);
		}
		ra *= Constants::DEG_TO_RAD;
		dec *= Constants::DEG_TO_RAD;
		const Vec3D pole =
		    Helpers::ecvToEcl({std::cos(dec) * std::cos(ra), std::cos(dec) * std::sin(ra), std::sin(dec)});
		return Eigen::Vector3d(pole.x, pole.y, pole.z).normalized();
	}
}  // namespace

TEST_P(PlanetaryZonalHarmonicsTest, AccelerationAndPartialsMatchPotential)
{
	const auto& body = GetParam();
	const double gm = body.gmKm3S2 * std::pow(86400.0, 2) / std::pow(149597870.7, 3);
	for (const double mjd : {51544.5, 60000.0, 70000.0}) {
		auto ctx = context();
		ctx.setEpochMjd(mjd);
		const Eigen::Vector3d r(ctx.R.x, ctx.R.y, ctx.R.z);
		const auto frame = bodyFixedTransformMjd(body.planet, mjd);
		ASSERT_TRUE(frame.valid);
		const Vec3D axis = Helpers::ecvToEcl(frame.equatorialRows[2]);
		const Eigen::Vector3d pole =
		    body.planet == Planet::Jupiter ? jupiterPole(mjd) : Eigen::Vector3d(axis.x, axis.y, axis.z).normalized();
		const auto potential = [&](const Eigen::Vector3d& p) {
			const double distance = p.norm(), s = p.dot(pole) / distance;
			const double rho = (body.radiusKm / 149597870.7) / distance;
			const double p2 = (3 * s * s - 1) / 2;
			const double p3 = (5 * s * s * s - 3 * s) / 2;
			const double p4 = (35 * s * s * s * s - 30 * s * s + 3) / 8;
			return -gm / distance *
			       (body.j2 * std::pow(rho, 2) * p2 + body.j3 * std::pow(rho, 3) * p3 +
			        body.j4 * std::pow(rho, 4) * p4);
		};
		Vec3D a;
		Eigen::Matrix3d dr = Eigen::Matrix3d::Zero(), dv = Eigen::Matrix3d::Zero(), numerical;
		orbital_core::forces::PlanetaryZonalHarmonics{}.evaluate(ctx, a, dr, dv);
		const Eigen::Vector3d actual(a.x, a.y, a.z);
		Eigen::Vector3d expected;
		const double h = r.norm() * 1e-4;
		for (int col = 0; col < 3; ++col) {
			Eigen::Vector3d d = Eigen::Vector3d::Zero();
			d[col] = h;
			expected[col] =
			    (potential(r - 2 * d) - 8 * potential(r - d) + 8 * potential(r + d) - potential(r + 2 * d)) / (12 * h);
			const auto sample = [&](double delta) {
				auto x = ctx;
				x.computePartials = false;
				double* coordinate = col == 0 ? &x.R.x : col == 1 ? &x.R.y : &x.R.z;
				*coordinate += delta;
				Vec3D value;
				Eigen::Matrix3d unusedR = Eigen::Matrix3d::Zero(), unusedV = Eigen::Matrix3d::Zero();
				orbital_core::forces::PlanetaryZonalHarmonics{}.evaluate(x, value, unusedR, unusedV);
				return Eigen::Vector3d(value.x, value.y, value.z);
			};
			numerical.col(col) = (8 * (sample(h) - sample(-h)) - (sample(2 * h) - sample(-2 * h))) / (12 * h);
		}
		EXPECT_LT((actual - expected).norm() / expected.norm(), 1e-8);
		EXPECT_LT((dr - numerical).norm() / dr.norm(), 1e-8);
		EXPECT_TRUE(dv.isZero(0.0));
	}
}

TEST_P(PlanetaryZonalHarmonicsTest, AppliesOnlyInsideRadiusAndWithPlanetEnabled)
{
	auto ctx = context();
	const auto acceleration = [](orbital_core::forces::ForceContext c) {
		Vec3D a;
		Eigen::Matrix3d dr = Eigen::Matrix3d::Zero(), dv = Eigen::Matrix3d::Zero();
		orbital_core::forces::PlanetaryZonalHarmonics{}.evaluate(c, a, dr, dv);
		return a.magnitude();
	};
	ctx.R = {0.099999, 0, 0};
	EXPECT_GT(acceleration(ctx), 0.0);
	ctx.R = {0.1, 0, 0};
	EXPECT_DOUBLE_EQ(acceleration(ctx), 0.0);
	ctx.R = {0.100001, 0, 0};
	EXPECT_DOUBLE_EQ(acceleration(ctx), 0.0);
	ctx.R = {0.01, 0, 0};
	ctx.bodyMask = orbital_core::planetaryBodyMask(EphemerisPlanet::Earth);
	EXPECT_DOUBLE_EQ(acceleration(ctx), 0.0);
}

TEST_P(PlanetaryZonalHarmonicsTest, PropagatorIncludesZonalAcceleration)
{
	constexpr double mjd = 60000.0;
	const auto planet = toEphemerisPlanet(GetParam().planet);
	const Vec3D center = ephemeris.getPlanetPositionMjd(planet, mjd);
	auto ctx = context();
	const Vec3D position = center + ctx.R;
	const Vec3D velocity{};
	NBodyPropagator propagator;
	propagator.setAllPlanetsEnabled(false);
	orbital_core::ForceModelSettings settings;
	settings.relativity = orbital_core::RelativityMode::Disabled;
	propagator.setForceModel(settings);
	const Vec3D without = propagator.accelerationAt(position, velocity, mjd + 2400000.5);
	propagator.setPlanetEnabled(planet, true);
	const Vec3D with = propagator.accelerationAt(position, velocity, mjd + 2400000.5);
	const Vec3D offset = center - position;
	const double distance = offset.magnitude();
	const double gm = ephemeris.gravitationalParameter(planet);
	ASSERT_GT(gm, 0.0);
	const Vec3D pointMass = offset * (gm / (distance * distance * distance));
	ctx.R = position;
	ctx.havePlanets = false;
	Vec3D zonal;
	Eigen::Matrix3d dr = Eigen::Matrix3d::Zero(), dv = Eigen::Matrix3d::Zero();
	orbital_core::forces::PlanetaryZonalHarmonics{}.evaluate(ctx, zonal, dr, dv);
	ASSERT_GT(zonal.magnitude(), 0.0);
	EXPECT_LT(((with - without) - pointMass - zonal).magnitude(), zonal.magnitude() * 1e-7);
}
