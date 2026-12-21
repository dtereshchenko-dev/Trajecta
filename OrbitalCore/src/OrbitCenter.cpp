#include "orbital_core/OrbitCenter.h"
#include "orbital_core/CometaryCoordinates.h"
#include "orbital_core/DE440Source.h"
#include "orbital_core/FitPipeline.h"
#include "orbital_core/hazard/EquinoctialCoordinates.h"
#include "propagator/RelativeGeometry.h"
#include "uncertainty/ElementJacobian.h"
#include <cmath>
#include <stdexcept>

namespace orbital_core {
	using Body = EphemerisPlanet;

	std::string_view orbitCenterName(Body body)
	{
		static constexpr std::array names{"Sun",    "Mercury", "Venus",   "Earth", "Mars", "Jupiter",
		                                  "Saturn", "Uranus",  "Neptune", "Moon",  "Pluto"};
		return names.at(static_cast<std::size_t>(body));
	}

	std::string_view PlanetocentricOrbit::origin() const
	{
		switch (body) {
			case Body::Mars:
				return "Mars system barycenter";
			case Body::Jupiter:
				return "Jupiter system barycenter";
			case Body::Saturn:
				return "Saturn system barycenter";
			case Body::Uranus:
				return "Uranus system barycenter";
			case Body::Neptune:
				return "Neptune system barycenter";
			case Body::Pluto:
				return "Pluto system barycenter";
			default:
				return orbitCenterName(body);
		}
	}

	bool PlanetocentricOrbit::usePeriapsis() const { return cometary::usesCometaryElements(e.value); }

	namespace {
		using namespace cometary;
		constexpr double km = Constants::AU_IN_METERS / 1000.0;
		constexpr double kmS = km / Constants::SECONDS_PER_DAY;
		constexpr double deg = Constants::RAD_TO_DEG;

		struct Origin {
			Body body;
			Vec3D r, v;
			double gm;
			Vec3D primaryPosition{};
		};

		Origin chooseCenter(const FitPipelineResult& result, OrbitCenter forced, const DE440Source& de)
		{
			const auto& orbit = *result.fit.orbit;
			Vec3D r[8], v[8], moonR, moonV;
			EphemerisForceTerms terms;
			de.getAllPlanetStatesMjd(orbit.epochMjd(), r, v, &moonR, &moonV, &terms);
			Origin best{Body::Sun, {}, {}, de.gravitationalParameter(Body::Sun)};
			if (!(best.gm > 0))
				throw EphemerisError("Missing solar GM");
			// Minimize r^5 / GM^2, equivalent to Find_Orb's max GM / r^2.5.
			// All ten candidates come from one DE interpolation; no trajectory search.
			auto score = [&](const Origin& origin) {
				const auto d = orbit.getR() - origin.r;
				const double d2 = d.dot(d);
				const double scale = d2 / origin.gm;
				return scale * scale * std::sqrt(d2);
			};
			double minimum = score(best);
			const int target = result.effectiveConfig.nbody.targetNaifId;
			for (auto body : orbitCenters) {
				if (body == Body::Sun || (forced && body != *forced))
					continue;
				const int number = body == Body::Pluto ? 9 : static_cast<int>(body);
				const int id = body == Body::Moon ? 301 : number * 100 + 99;
				if (target == id || (body != Body::Moon && target == number)) {
					if (forced)
						throw std::invalid_argument("Cannot use the target itself as orbit center");
					continue;
				}
				Origin candidate{body, {}, {}, de.gravitationalParameter(body)};
				if (body == Body::Moon) {
					candidate.r = moonR;
					candidate.v = moonV;
					candidate.primaryPosition = r[2];
				} else if (body == Body::Pluto) {
					candidate.r = terms.plutoPosition;
					candidate.v = terms.plutoVelocity;
				} else {
					candidate.r = r[number - 1];
					candidate.v = v[number - 1];
				}
				if (!(candidate.gm > 0) || candidate.r.isNull())
					throw EphemerisError("Missing DE state or GM for orbit center");
				if (forced)
					return candidate;
				const auto distance = score(candidate);
				if (distance < minimum) {
					best = candidate;
					minimum = distance;
				}
			}
			if (forced)
				throw std::invalid_argument("Unknown orbit center");
			return best;
		}

		OrbitQuantity quantity(double value, double scale, double variance)
		{
			OrbitQuantity out{value * scale};
			if (std::isfinite(variance) && variance >= 0)
				out.sigma = scale * std::sqrt(variance);
			return out;
		}

		double varianceAt(const FitParameterCovariance& covariance, int i)
		{
			return covariance.size() ? covariance(i, i) : std::numeric_limits<double>::quiet_NaN();
		}

		FitParameterCovariance projectCovariance(const FitParameterCovariance& covariance, const Matrix6& jacobian)
		{
			if (!covariance.size())
				return {};
			Eigen::MatrixXd transform = Eigen::MatrixXd::Identity(covariance.rows(), covariance.cols());
			transform.topLeftCorner<6, 6>() = jacobian;
			const Eigen::MatrixXd projected = transform * covariance * transform.transpose();
			if (!projected.allFinite())
				return {};
			return (0.5 * (projected + projected.transpose())).eval();
		}

		PlanetocentricState relativeState(const OrbitProjections& fit, const Origin& origin, double outputMjd,
		                                  DE440Source& de)
		{
			PlanetocentricState out{};
			out.epochMjd = fit.cartesian.epochMjdTdb;
			const auto center = out.epochMjd == outputMjd
			                        ? EphemerisRecord{fit.fitOrbit->getEpoch(), origin.r, origin.v}
			                        : de.queryMjd(origin.body, out.epochMjd);
			const auto r = fit.fitOrbit->getR() - center.R;
			const auto v = fit.fitOrbit->getV() * Constants::GAUSS_K - center.V;
			const Vector6 units(km, km, km, kmS, kmS, kmS);
			out.covariance = projectCovariance(fit.cartesian.covariance, units.asDiagonal());
			for (int i = 0; i < 6; ++i)
				out.components[i] = quantity((i < 3 ? r[i] : v[i - 3]) * units(i), 1, varianceAt(out.covariance, i));
			return out;
		}

		void setClassical(PlanetocentricOrbit& out, const Vector6& elements, const FitParameterCovariance& cot,
		                  double gm)
		{
			const double q = elements(0), e = elements(1), nu = elements(5);
			const bool bound = e < 1;
			const bool peri = cometary::usesCometaryElements(e);
			const Vector6 units(km, 1, deg, deg, deg, deg);
			Matrix6 transform = units.asDiagonal();
			if (!peri)
				transform = units.asDiagonal() * uncertainty::cometaryToKeplerianJacobian(elements);
			out.classicalCovariance = projectCovariance(cot, transform);
			Matrix6 cov;
			if (cot.size())
				cov = cot.topLeftCorner<6, 6>();
			else
				cov.setConstant(std::numeric_limits<double>::quiet_NaN());
			out.q = quantity(q, km, cov(0, 0));
			out.e = quantity(e, 1, cov(1, 1));
			out.inclination = quantity(elements(2), deg, cov(2, 2));
			out.node = quantity(elements(3), deg, cov(3, 3));
			out.periapsis = quantity(elements(4), deg, cov(4, 4));
			out.trueAnomaly = quantity(bound ? nu : Helpers::wrapPi(nu), deg, cov(5, 5));
			const auto variance = [&](double dq, double de) {
				return dq * dq * cov(0, 0) + 2 * dq * de * cov(0, 1) + de * de * cov(1, 1);
			};
			const double inv = (1 - e) / q;
			out.inverseA = quantity(inv, 1 / km, variance(-inv / q, -1 / q));
			if (inv == 0)
				return;
			const double a = 1 / inv;
			const double varA = variance(a / q, a / (1 - e));
			const double n = std::sqrt(gm * std::abs(inv)) * std::abs(inv);
			out.a = peri ? quantity(a, km, varA) : quantity(a * km, 1, varianceAt(out.classicalCovariance, 0));
			out.meanMotion = quantity(n, deg, 2.25 * n * n * inv * inv * varA);
			if (!bound)
				return;
			const double p = Constants::TWOPI / n;
			out.period = quantity(p, 1, 2.25 * p * p * inv * inv * varA);
			out.apocenter = quantity(a * (1 + e), km, variance((1 + e) / (1 - e), 2 * a / (1 - e)));
			if (peri)
				return;
			const double E = Calculations::excentricAnomaly(Vec3D(e, 0, 0), nu, OrbitType::Elliptical);
			out.meanAnomaly = quantity((E - e * std::sin(E)) * deg, 1, varianceAt(out.classicalCovariance, 5));
		}

		PlanetocentricOrbit project(const OrbitProjections& fit, const Origin& center, DE440Source& de)
		{
			const auto& output = fit.output;
			const auto& orbit = *output.orbit;
			PlanetocentricOrbit out{};
			const detail::RelativeGeometry geometry(de, center.body);
			out.dynamics = geometry.state(orbit.getR(), orbit.getV() * Constants::GAUSS_K, center.r, center.v,
			                              center.r - center.primaryPosition);
			const auto& r = out.dynamics.positionAu;
			const auto& v = out.dynamics.velocityAuPerDay;
			out.body = center.body;
			out.epochMjd = orbit.epochMjd();
			out.gmKm3PerS2 = center.gm * km * kmS * kmS;
			if (fit.cartesian.available())
				out.fitState = relativeState(fit, center, out.epochMjd, de);
			Vector6 state;
			state << r.x, r.y, r.z, v.x, v.y, v.z;
			const double speedScale = Constants::GAUSS_K / std::sqrt(center.gm);
			state.tail<3>() *= speedScale;
			const auto elementCovariance = [&](std::optional<Matrix6> jac,
			                                   const Vector6& units) -> FitParameterCovariance {
				if (!jac)
					return {};
				jac->rightCols<3>() *= speedScale;
				return projectCovariance(output.covariance, units.asDiagonal() * *jac);
			};
			const auto elements = cometary::fromCartesian(state);
			if (elements) {
				const auto cot = elementCovariance(cometary::cartesianToElementsJacobian(*elements), Vector6::Ones());
				setClassical(out, *elements, cot, center.gm);
			}
			namespace equ = hazard::equinoctial;
			if (const auto eq = equ::fromCartesian(state)) {
				const Vector6 units(km, 1, 1, 1, 1, deg);
				out.equinoctialCovariance = elementCovariance(equ::cartesianToElementsJacobian(*eq), units);
				auto& values = out.equinoctial.emplace();
				for (int i = 0; i < 6; ++i)
					values[i] = quantity((*eq)(i)*units(i), 1, varianceAt(out.equinoctialCovariance, i));
				if (!elements) {
					// Circular orbit: periapsis and anomaly are undefined; longitude is not.
					out.a = values[0];
					out.e.value = std::hypot((*eq)(1), (*eq)(2));
					out.inclination.value = 2 * std::atan(std::hypot((*eq)(3), (*eq)(4))) * deg;
					out.q.value = out.apocenter.value = out.a.value;
					out.inverseA.value = 1 / out.a.value;
					const double n = std::sqrt(center.gm / std::pow((*eq)(0), 3));
					out.meanMotion.value = n * deg;
					out.period.value = Constants::TWOPI / n;
				}
			}
			if (!elements && !out.equinoctial)
				throw std::domain_error("Undefined relative orbit at this epoch");
			return out;
		}
	}  // namespace

	OrbitView OrbitView::withCenter(const FitPipelineResult& result, OrbitCenter selected) const
	{
		OrbitView view{selected, {}, heliocentric};
		if (!heliocentric || !heliocentric->matches(result.fit))
			view.heliocentric = std::make_shared<const OrbitProjections>(projectOrbit(result.fit));
		if (selected == Body::Sun || !result.fit.orbit)
			return view;
		try {
			auto* de = dynamic_cast<DE440Source*>(getDefaultEphemerisSource());
			if (!de || !de->isAvailable())
				throw EphemerisError("Planetocentric elements require planetary ephemerides");
			auto center = chooseCenter(result, selected, *de);
			if (center.body != Body::Sun)
				view.relative = project(*view.heliocentric, center, *de);
		} catch (const EphemerisError&) {
			if (selected)
				throw;
		} catch (const std::domain_error&) {
			if (selected)
				throw;
		}
		return view;
	}

	OrbitView makeOrbitView(const FitPipelineResult& result, OrbitCenter requested)
	{
		return OrbitView{}.withCenter(result, requested);
	}
}  // namespace orbital_core
