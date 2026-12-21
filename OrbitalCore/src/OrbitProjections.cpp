#include "orbital_core/OrbitProjections.h"
#include "hazard/LovCoordinateChart.h"
#include "orbital_core/CometaryCoordinates.h"
#include "orbital_core/Constants.h"
#include "orbital_core/Types.h"
#include "uncertainty/ElementJacobian.h"
#include <cmath>
#include <limits>
#include <utility>

namespace orbital_core {
	namespace {
		OrbitProjection projection(double epoch, Eigen::VectorXd values, FitParameterCovariance covariance,
		                           int firstAngle = 6)
		{
			if (values.size() < 6)
				return {};
			for (int i = firstAngle; i < 6; ++i)
				values(i) = Convertors::radiansToDegrees(values(i));
			Eigen::VectorXd sigmas = Eigen::VectorXd::Constant(values.size(), std::numeric_limits<double>::quiet_NaN());
			if (covariance.size()) {
				for (int i = firstAngle; i < 6; ++i)
					covariance.row(i) *= Constants::RAD_TO_DEG;
				for (int i = firstAngle; i < 6; ++i)
					covariance.col(i) *= Constants::RAD_TO_DEG;
				for (Eigen::Index i = 0; i < values.size(); ++i)
					if (covariance(i, i) >= 0.0)
						sigmas(i) = std::sqrt(covariance(i, i));
			}
			auto spectrum = uncertainty::covarianceSpectrum(covariance);
			return {epoch, std::move(values), std::move(covariance), std::move(sigmas), std::move(spectrum)};
		}

		OrbitProjection cartesian(OrbitEstimate fit, const NonGravModel& ng)
		{
			if (!fit.orbit)
				return {};
			Eigen::VectorXd values(6 + ng.numFitParams());
			const auto r = fit.orbit->getR();
			const auto v = fit.orbit->getV() * Constants::GAUSS_K;
			values.head<6>() << r.x, r.y, r.z, v.x, v.y, v.z;
			for (int i = 0; i < ng.numFitParams(); ++i)
				values(6 + i) = ng.fitParameterValue(i);
			return projection(fit.orbit->epochMjd(), std::move(values), std::move(fit.covariance));
		}

		OrbitProjection keplerian(const OrbitEstimate& output, const NonGravModel& ng)
		{
			auto values = hazard::keplerianCoordinates(*output.orbit, ng);
			if (!values)
				return {};
			FitParameterCovariance covariance;
			if (output.covariance.size()) {
				if (const auto jac = uncertainty::physicalToKeplerianJacobian(*values)) {
					const auto projected = (*jac * output.covariance * jac->transpose()).eval();
					covariance = (0.5 * (projected + projected.transpose())).eval();
				}
			}
			return projection(output.orbit->epochMjd(), std::move(*values), std::move(covariance), 2);
		}
	}  // namespace

	bool OrbitProjections::matchesModel(const NonGravModel& model) const
	{
		if (!nonGrav.enabled() || !model.enabled())
			return nonGrav.enabled() == model.enabled();
		return nonGrav.model() == model.model() && nonGrav.fitParameterMask() == model.fitParameterMask() &&
		       nonGrav.A1() == model.A1() && nonGrav.A2() == model.A2() && nonGrav.A3() == model.A3() &&
		       nonGrav.DT() == model.DT();
	}

	bool OrbitProjections::matches(const FitResult& fit) const
	{
		const auto sameState = [](const auto& a, const auto& b) {
			if (!a || !b)
				return !a && !b;
			return a->epochMjd() == b->epochMjd() && (a->getR() - b->getR()).isNull() &&
			       (a->getV() - b->getV()).isNull();
		};
		if (!sameState(fitOrbit, fit.fitEpochOrbit) || !sameState(output.orbit, fit.orbit) ||
		    !matchesModel(fit.finalNonGrav))
			return false;
		const auto sameCovariance = [](const auto& a, const auto& b) {
			return a.rows() == b.rows() && a.cols() == b.cols() && a == b;
		};
		return sameCovariance(cartesian.covariance, fit.estimate(SolutionEpoch::Fit).covariance) &&
		       sameCovariance(output.covariance, fit.estimate(SolutionEpoch::Output).covariance);
	}

	OrbitProjections projectOrbit(const FitResult& fit)
	{
		OrbitProjections out;
		const auto& ng = fit.finalNonGrav;
		if (fit.fitEpochOrbit)
			out.fitOrbit = std::make_shared<const Orbit>(*fit.fitEpochOrbit);
		out.nonGrav = ng;
		out.cartesian = cartesian(fit.estimate(SolutionEpoch::Fit), ng);
		out.output = fit.estimate(SolutionEpoch::Output);
		if (!out.output.orbit)
			return out;
		out.output.orbit = fit.orbit == fit.fitEpochOrbit ? out.fitOrbit : std::make_shared<const Orbit>(*fit.orbit);
		const auto& output = out.output;
		const auto& orbit = *output.orbit;
		out.cometary = cometary::usesCometaryElements(orbit.getExcentricity());
		if (out.cometary) {
			auto cot = hazard::makeCometaryLovChart(orbit, output.covariance, ng);
			out.classical = projection(orbit.epochMjd(), std::move(cot.nominalCoordinates),
			                           cot.valid ? std::move(cot.coordinateCovariance) : FitParameterCovariance{}, 2);
		} else {
			out.classical = keplerian(output, ng);
		}
		auto equ = hazard::makeEquinoctialLovChart(orbit, output.covariance, ng);
		if (equ.valid) {
			out.equinoctialCovarianceRadians = std::move(equ.coordinateCovariance);
			out.equinoctialSpectrumRadians = uncertainty::covarianceSpectrum(out.equinoctialCovarianceRadians);
		}
		out.equinoctial =
		    projection(orbit.epochMjd(), std::move(equ.nominalCoordinates), out.equinoctialCovarianceRadians, 5);
		return out;
	}
}  // namespace orbital_core
