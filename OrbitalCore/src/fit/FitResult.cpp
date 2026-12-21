#include "orbital_core/FitResult.h"

namespace orbital_core {
	OrbitEstimate FitResult::estimate(SolutionEpoch epoch) const
	{
		OrbitEstimate result{epoch == SolutionEpoch::Fit ? fitEpochOrbit : orbit, {}};
		if (!result.orbit)
			return result;

		const auto& u = uncertainty;
		const auto& output = u.outputCovariance;
		const bool atFit = fitEpochOrbit && result.orbit->epochMjd() == fitEpochOrbit->epochMjd();
		if (!atFit && output.epochMjdTdb != result.orbit->epochMjd())
			return result;

		const auto& full = atFit ? u.fitParameterCovariance : output.parameters;
		const auto n = 6 + finalNonGrav.numFitParams();
		if (full.rows() == n && full.cols() == n && full.allFinite() && !full.isZero(0.0))
			result.covariance = full;
		else if (atFit && n == 6 && full.size() == 0 && u.cartesianStateCovariance.allFinite() &&
		         !u.cartesianStateCovariance.isZero(0.0))
			result.covariance = u.cartesianStateCovariance;
		return result;
	}
}  // namespace orbital_core
