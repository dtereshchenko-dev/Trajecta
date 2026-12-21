#include <gtest/gtest.h>
#include "orbital_core/DE440Source.h"
#include "orbital_core/FitPipeline.h"
#include "orbital_core/OrbitCenter.h"
#include "orbital_core/StateVectors.h"
#include "orbital_core/TimeScale.h"

namespace {
	using namespace orbital_core;
	using Body = EphemerisPlanet;

	class OrbitCenterTest : public ::testing::Test {
	   protected:
		static constexpr double epoch = 60000;
		static constexpr double km = Constants::AU_IN_METERS / 1000;
		DE440Source de;
		IEphemerisSource* previous = getDefaultEphemerisSource();
		FitPipelineResult result;

		void SetUp() override
		{
			if (!de.isAvailable())
				GTEST_SKIP();
			setDefaultEphemerisSource(&de);
		}

		void TearDown() override { setDefaultEphemerisSource(previous); }

		void setState(Vec3D r, Vec3D v)
		{
			result.fit.orbit = make_orbit_from_states_vectors({r, v / Constants::GAUSS_K}, time::jdFromMjd(epoch));
		}
	};

	TEST_F(OrbitCenterTest, RelativeStateAtFitEpochAndElementsAtOutputEpoch)
	{
		constexpr double r = 0.0001, a = r / 0.8;
		const auto earth = de.queryMjd(Body::Earth, epoch);
		const double gm = de.gravitationalParameter(Body::Earth);
		const double speed = std::sqrt(1.2 * gm / r);
		setState(earth.R + Vec3D(r, 0, 0), earth.V + Vec3D(0, 0.8 * speed, 0.6 * speed));
		auto& u = result.fit.uncertainty;
		const auto earlier = de.queryMjd(Body::Earth, epoch - 1);
		result.fit.fitEpochOrbit = make_orbit_from_states_vectors(
		    {earlier.R + Vec3D(2 * r, 0, 0), (earlier.V + Vec3D(0, speed, 0)) / Constants::GAUSS_K},
		    time::jdFromMjd(epoch - 1));
		u.cartesianStateCovariance(0, 0) = 4e-16;
		u.outputCovariance = {epoch, StateCov6x6::Zero()};
		u.outputCovariance.parameters(0, 0) = 1e-16;
		const auto view = makeOrbitView(result);
		ASSERT_EQ(view.center(), Body::Earth);
		const auto& o = *view.relative;
		ASSERT_TRUE(o.fitState);
		EXPECT_EQ(o.fitState->epochMjd, epoch - 1);
		EXPECT_NEAR(o.fitState->components[4].value, speed * km / 86400, 1e-9);
		EXPECT_NEAR(o.fitState->components[0].value, 2 * r * km, 1e-6);
		EXPECT_NEAR(o.fitState->components[0].sigma, 2e-8 * km, 1e-12);
		EXPECT_NEAR(o.e.value, 0.2, 1e-10);
		EXPECT_NEAR(o.a.value, a * km, 1e-5);
		EXPECT_NEAR(o.dynamics.specificEnergyAu2PerDay2, -gm / (2 * a), 1e-15);
		EXPECT_NEAR(o.dynamics.hillRatio(), r / o.dynamics.hillRadiusAu, 1e-12);
		EXPECT_NEAR(o.period.value, Constants::TWOPI * std::sqrt(a * a * a / gm), 1e-10);
		EXPECT_NEAR(o.a.sigma, 2 * std::pow(a / r, 2) * 1e-8 * km, 1e-6);
		ASSERT_TRUE(o.equinoctial);
		EXPECT_NEAR(o.equinoctial->front().sigma, o.a.sigma, 1e-6);
		ASSERT_EQ(o.classicalCovariance.rows(), 6);
		ASSERT_EQ(o.equinoctialCovariance.rows(), 6);
		EXPECT_NEAR(o.classicalCovariance(0, 1), o.a.sigma * o.e.sigma, 1e-15);
		EXPECT_NEAR(o.equinoctialCovariance(0, 0), o.a.sigma * o.a.sigma, 1e-6);
		u.outputCovariance.epochMjdTdb += 1;
		auto other = view.withCenter(result, Body::Earth);
		ASSERT_TRUE(other.relative);
		EXPECT_TRUE(std::isnan(other.relative->a.sigma));
	}

	TEST_F(OrbitCenterTest, MoonCompetesWithEarthAndCanBeOverridden)
	{
		const auto earth = de.queryMjd(Body::Earth, epoch);
		const auto moon = de.queryMjd(Body::Moon, epoch);
		auto at = [&](double fraction) {
			setState(earth.R + (moon.R - earth.R) * fraction, moon.V + Vec3D(0, 0, 0.0001));
			return makeOrbitView(result).center();
		};
		EXPECT_EQ(at(0.5), Body::Earth);
		EXPECT_EQ(at(0.9), Body::Moon);
		EXPECT_EQ(makeOrbitView(result, Body::Earth).center(), Body::Earth);
		EXPECT_EQ(at(10), Body::Sun);
	}

	TEST_F(OrbitCenterTest, FlybyDoesNotAcquireAPeriod)
	{
		const auto earth = de.queryMjd(Body::Earth, epoch);
		constexpr double r = 0.0001;
		const double speed = 1.7 * std::sqrt(de.gravitationalParameter(Body::Earth) / r);
		setState(earth.R + Vec3D(r, 0, 0), earth.V + Vec3D(0, 0.8 * speed, 0.6 * speed));
		const auto view = makeOrbitView(result);
		ASSERT_EQ(view.center(), Body::Earth);
		EXPECT_NEAR(view.relative->q.value, r * km, 1e-5);
		EXPECT_NEAR(view.relative->e.value, 1.89, 1e-9);
		EXPECT_GT(view.relative->dynamics.energyKm2PerS2(), 0);
		EXPECT_FALSE(view.relative->equinoctial);
		EXPECT_TRUE(std::isnan(view.relative->period.value));
	}
}  // namespace
