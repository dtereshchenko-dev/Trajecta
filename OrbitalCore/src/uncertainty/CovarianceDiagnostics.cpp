#include "orbital_core/uncertainty/CovarianceDiagnostics.h"
#ifdef ORBITAL_CORE_HAZARD_AVAILABLE
#include "hazard/LovCoordinateChart.h"
#endif
#include <Eigen/Eigenvalues>
#include <cmath>

namespace orbital_core::uncertainty {

	std::optional<CovarianceSpectrum> covarianceSpectrum(const FitParameterCovariance& covariance)
	{
		if (covariance.rows() == 0 || covariance.rows() != covariance.cols() || !covariance.allFinite() ||
		    covariance.isZero(0.0))
			return std::nullopt;
		const Eigen::MatrixXd symmetric = covariance.selfadjointView<Eigen::Upper>();
		Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(symmetric);
		if (solver.info() != Eigen::Success)
			return std::nullopt;
		CovarianceSpectrum result;
		result.signedSigmas = solver.eigenvalues().unaryExpr(
		    [](double value) { return std::copysign(std::sqrt(std::abs(value)), value); });
		result.weakDirection = solver.eigenvectors().col(solver.eigenvalues().size() - 1);
		if (result.weakDirection(0) < 0.0)
			result.weakDirection = -result.weakDirection;
		return result;
	}

	std::optional<CovarianceDiagnostics> describeCovariance(const FitResult& result, CovarianceBasis basis)
	{
		auto estimate =
		    result.estimate(basis == CovarianceBasis::Cartesian ? SolutionEpoch::Fit : SolutionEpoch::Output);
		if (!estimate.orbit || !estimate.covariance.size())
			return std::nullopt;
		CovarianceDiagnostics out;
		if (basis == CovarianceBasis::Equinoctial) {
#ifdef ORBITAL_CORE_HAZARD_AVAILABLE
			auto chart = hazard::makeEquinoctialLovChart(*estimate.orbit, estimate.covariance, result.finalNonGrav);
			if (!chart.valid)
				return std::nullopt;
			out.covariance = std::move(chart.coordinateCovariance);
#else
			return std::nullopt;
#endif
		} else {
			out.covariance = std::move(estimate.covariance);
		}
		out.epochMjdTdb = estimate.orbit->epochMjd();
		out.objectiveScale = result.uncertainty.covarianceObjectiveScale;
		out.spectrum = covarianceSpectrum(out.covariance);
		return out;
	}

}  // namespace orbital_core::uncertainty
