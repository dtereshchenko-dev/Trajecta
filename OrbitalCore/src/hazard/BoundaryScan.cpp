#include "BoundaryScan.h"
#include "orbital_core/hazard/BodyFixedFrame.h"
#include "orbital_core/hazard/SurfaceGeometry.h"
#include "orbital_core/hazard/PlanetData.h"
#include "orbital_core/SpkReader.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace orbital_core::hazard::boundary {
	std::optional<NominalEarthEntry> nearbyNominalEarthEntry(const FitPipelineResult& source, std::stop_token cancel)
	{
		const auto& fit = source.fit;
		const auto& forces = source.effectiveConfig.nbody;
		const auto& referenceOrbit = fit.fitEpochOrbit ? fit.fitEpochOrbit : fit.orbit;
		if (!fit.converged || !referenceOrbit || !forces.enabled)
			return std::nullopt;
		if (source.observations.all.empty())
			throw std::invalid_argument("Nominal entry search requires fitted observations");
		double startMjd = -std::numeric_limits<double>::infinity();
		for (const auto& observation : source.fittedObservations()) {
			const double epoch = observation.epochMjdTdb();
			if (!std::isfinite(epoch))
				throw std::invalid_argument("Invalid fitted observation epoch");
			startMjd = std::max(startMjd, epoch);
		}
		if (!std::isfinite(startMjd))
			throw std::invalid_argument("Nominal entry search requires a fitted observation epoch");
		auto* eph = getDefaultEphemerisSource();
		if (!eph || !eph->isAvailable())
			throw std::runtime_error("Planetary ephemerides are unavailable for nominal entry search");
		const auto& orbit = *referenceOrbit;
		const double epoch = orbit.epochMjd();
		const auto position = orbit.getR(), velocity = orbit.getV() * Constants::GAUSS_K;
		constexpr double altitudeKm = 50.0;
		if (!std::isfinite(forces.stepSize) || forces.stepSize <= 0)
			throw std::invalid_argument("Invalid accepted propagation step");
		if (forces.useSb441 && (!getDefaultAsteroidSource() || !getDefaultAsteroidSource()->isAvailable()))
			throw std::runtime_error("SB441 is unavailable for nominal entry search");
		NBodyPropagator propagator(IntegratorKind::RA15);
		propagator.setStepSize(forces.stepSize);
		propagator.setPlanetMask(forces.planetMask);
		propagator.setUseSb441(forces.useSb441);
		propagator.setForceModel(forces.forceModel);
		propagator.setTargetNaifId(forces.targetNaifId);
		propagator.setInactiveInteriorMassPolicy(forces.inactiveInteriorMassPolicy);
		propagator = propagator.forEncounterMonitoring(*eph);
		std::array<double, 6> state{position.x, position.y, position.z, velocity.x, velocity.y, velocity.z};
		double stateEpoch = epoch;
		if (startMjd < epoch) {
			std::vector<NBodyPropagator::StateVel> samples;
			const auto earlier = propagator.propagateUntilSurfaceMjd(
			    position, velocity, epoch, std::array{startMjd}, samples, EphemerisPlanet::Earth,
			    planetRadiusKm(Planet::Earth), *eph, fit.finalNonGrav,
			    NBodyPropagator::SurfaceShape::ReferenceEllipsoid, altitudeKm, cancel);
			if (cancel.stop_requested())
				throw std::runtime_error("Nominal entry search cancelled");
			if (earlier.hitSurface)
				throw std::runtime_error(
				    "Nominal trajectory intersects Earth between the last observation and fit epoch");
			if (earlier.mjd != startMjd)
				throw std::runtime_error("Incomplete propagation to the last observation");
			state = {earlier.R.x, earlier.R.y, earlier.R.z, earlier.V.x, earlier.V.y, earlier.V.z};
			stateEpoch = startMjd;
		}
		const auto result = search(state, stateEpoch, fit.finalNonGrav, Planet::Earth, startMjd, startMjd + 60.0,
		                           altitudeKm, propagator, *eph, cancel);
		if (result.beforeInterval)
			throw std::runtime_error("Nominal trajectory enters Earth before the last fitted observation");
		if (!result.entry)
			return std::nullopt;
		return NominalEarthEntry{altitudeKm, *result.entry};
	}

	SearchResult search(const std::array<double, 6>& state, double epochMjdTdb, const NonGravModel& nonGrav,
	                    Planet planet, double startMjdTdb, double endMjdTdb, double altitudeKm,
	                    NBodyPropagator& propagator, IEphemerisSource& ephemeris, std::stop_token cancel)
	{
		constexpr double auKm = Constants::AU_IN_METERS / 1000.0;
		const auto target = toEphemerisPlanet(planet);
		std::vector<double> targets;
		if (startMjdTdb > epochMjdTdb)
			targets.push_back(startMjdTdb);
		targets.push_back(endMjdTdb);
		std::vector<NBodyPropagator::StateVel> outputs;
		const auto& x = state;
		const auto terminal = propagator.propagateUntilSurfaceMjd(
		    {x[0], x[1], x[2]}, {x[3], x[4], x[5]}, epochMjdTdb, targets, outputs, target, planetRadiusKm(planet),
		    ephemeris, nonGrav,
		    planet == Planet::Earth ? NBodyPropagator::SurfaceShape::ReferenceEllipsoid
		                            : NBodyPropagator::SurfaceShape::Sphere,
		    altitudeKm, cancel);
		if (cancel.stop_requested())
			throw std::runtime_error("MC cancelled");
		if (terminal.hitSurface && terminal.mjd == epochMjdTdb)
			throw std::runtime_error("MC clone starts inside the requested boundary");
		if (!terminal.hitSurface && terminal.mjd != endMjdTdb)
			throw std::runtime_error("Incomplete MC interval propagation");
		if (!terminal.hitSurface)
			return {};
		if (terminal.mjd < startMjdTdb)
			return {.beforeInterval = true};
		const auto body = ephemeris.queryMjd(target, terminal.mjd);
		const auto r = (terminal.R - body.R) * auKm;
		const auto v = (terminal.V - body.V) * (auKm / 86400.0);
		if (!std::isfinite(r.dot(r)) || !std::isfinite(v.dot(v)))
			throw std::runtime_error("Non-finite MC boundary state");
		const auto fixed = icrfToBodyFixedMjd(planet, r, terminal.mjd, &ephemeris);
		const auto ll = latLonFromBodyFixed(planet, fixed);
		if (!ll.valid)
			throw std::runtime_error("MC body-fixed conversion failed");
		return {.entry = BoundaryCrossing{terminal.mjd, r, v, ll.latitudeDeg, ll.longitudeDeg}};
	}
}  // namespace orbital_core::hazard::boundary
