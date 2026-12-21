#pragma once

#include <Eigen/Core>
#include <cmath>

namespace orbital_core::forces::detail {
	struct ZonalParameters {
		double radiusAu;
		double j2;
		double j3;
		double j4;
	};

	struct ZonalResult {
		Eigen::Vector3d a = Eigen::Vector3d::Zero();
		Eigen::Matrix3d dadr = Eigen::Matrix3d::Zero();
	};

	[[nodiscard]] inline ZonalResult evaluateZonals(const Eigen::Vector3d& rEq, double gm, const ZonalParameters& c,
	                                                bool computePartials) noexcept
	{
		ZonalResult out;
		const double r2 = rEq.squaredNorm();
		if (r2 < 1e-24)
			return out;
		const double invR = 1.0 / std::sqrt(r2);
		const Eigen::Vector3d u = rEq * invR;
		const double s = u.z(), s2 = s * s, s4 = s2 * s2;
		const double rho = c.radiusAu * invR, rho2 = rho * rho, g = gm / r2;
		const double q2 = g * c.j2 * rho2;
		const double q3 = g * c.j3 * rho2 * rho;
		const double q4 = g * c.j4 * rho2 * rho2;
		const double A2 = 1.5 * (5.0 * s2 - 1.0), B2 = 3.0 * s;
		const double A3 = 2.5 * s * (7.0 * s2 - 3.0), B3 = 1.5 * (5.0 * s2 - 1.0);
		const double A4 = 0.625 * (63.0 * s4 - 42.0 * s2 + 3.0), B4 = 2.5 * s * (7.0 * s2 - 3.0);
		const double radial = q2 * A2 + q3 * A3 + q4 * A4;
		const double axial = q2 * B2 + q3 * B3 + q4 * B4;
		out.a = radial * u;
		out.a.z() -= axial;
		if (!computePartials)
			return out;
		const double D2 = 15.0 * s;
		const double D3 = 7.5 * (7.0 * s2 - 1.0);
		const double D4 = 52.5 * s * (3.0 * s2 - 1.0);
		const double uu = -q2 * (5.0 * A2 + s * D2) - q3 * (6.0 * A3 + s * D3) - q4 * (7.0 * A4 + s * D4);
		const double uz = q2 * D2 + q3 * D3 + q4 * D4;
		const double zz = 3.0 * q2 + 15.0 * s * q3 + 7.5 * (7.0 * s2 - 1.0) * q4;
		out.dadr = uu * (u * u.transpose());
		out.dadr.diagonal().array() += radial;
		out.dadr.col(2) += uz * u;
		out.dadr.row(2) += uz * u.transpose();
		out.dadr(2, 2) -= zz;
		out.dadr *= invR;
		return out;
	}
}  // namespace orbital_core::forces::detail
