#include "ExportInternal.h"
#include "orbital_core/Constants.h"
#include "orbital_core/IEphemerisSource.h"
#include "orbital_core/StateVectors.h"
#include "orbital_core/Types.h"
#include "orbital_core/hazard/Moid.h"
#include <Eigen/Cholesky>
#include <algorithm>
#include <charconv>
#include <cmath>
#include <stdexcept>

namespace orbital_core::export_detail {
	[[nodiscard]] std::string readableNumber(double value)
	{
		char buffer[64];
		const auto result = std::to_chars(buffer, buffer + sizeof(buffer), value);
		if (result.ec != std::errc{})
			throw std::runtime_error("Cannot format readable number");
		return {buffer, result.ptr};
	}

	const photometry::Solution& ExportSession::asteroid()
	{
		if (!asteroid_)
			asteroid_ =
			    photometry::fit(photometry::observations(*context.fitResult).data(), context.photometry.asteroidG);
		return *asteroid_;
	}

	const photometry::CometSolution& ExportSession::comet()
	{
		if (!comet_)
			comet_ = photometry::fitComet(photometry::observations(*context.fitResult).data(), context.photometry);
		return *comet_;
	}

	std::optional<double> ExportSession::absoluteMagnitude()
	{
		if (context.cometPhotometry)
			return std::nullopt;
		const auto h = asteroid().absoluteMagnitude;
		return h && std::isfinite(*h) ? h : std::nullopt;
	}

	namespace {
		[[nodiscard]] bool finiteVector(const Vec3D& v) noexcept
		{
			return std::isfinite(v.x) && std::isfinite(v.y) && std::isfinite(v.z);
		}

		[[nodiscard]] std::optional<NodalDistances> nodalDistances(const Vec3D& objectR, const Vec3D& objectVCanonical,
		                                                           const Vec3D& earthR,
		                                                           const Vec3D& earthVCanonical) noexcept
		{
			if (!finiteVector(objectR) || !finiteVector(objectVCanonical) || !finiteVector(earthR) ||
			    !finiteVector(earthVCanonical))
				return std::nullopt;

			const Vec3D cObject = objectR.cross(objectVCanonical);
			const Vec3D cEarth = earthR.cross(earthVCanonical);
			const Vec3D node = cEarth.cross(cObject);
			const double nodeNorm = node.magnitude();
			const double objectRNorm = objectR.magnitude();
			const double earthRNorm = earthR.magnitude();
			if (nodeNorm <= 0.0 || objectRNorm <= 0.0 || earthRNorm <= 0.0)
				return std::nullopt;

			constexpr double kObjectMu = 1.0;
			constexpr double kEarthOrbitMu = 1.0 + Constants::GM_EARTH_PLUS_MOON / Constants::GM_SUN;

			Vec3D objectLenz = objectVCanonical.cross(cObject) / kObjectMu - objectR / objectRNorm;
			Vec3D earthLenz = earthVCanonical.cross(cEarth) / kEarthOrbitMu - earthR / earthRNorm;

			const double objectE = objectLenz.magnitude();
			const double earthE = earthLenz.magnitude();
			if (objectE <= 0.0 || earthE <= 0.0)
				return std::nullopt;

			const double cosObject = std::clamp(node.dot(objectLenz) / (nodeNorm * objectE), -1.0, 1.0);
			const double cosEarth = std::clamp(node.dot(earthLenz) / (nodeNorm * earthE), -1.0, 1.0);

			const double objectC2 = cObject.dot(cObject);
			const double earthC2 = cEarth.dot(cEarth);
			const double objectQ = (objectC2 / kObjectMu) / (1.0 + objectE);
			const double earthQ = (earthC2 / kEarthOrbitMu) / (1.0 + earthE);

			const double objectRp = objectQ * (1.0 + objectE) / (1.0 + objectE * cosObject);
			const double objectRm = objectQ * (1.0 + objectE) / (1.0 - objectE * cosObject);
			const double earthRp = earthQ * (1.0 + earthE) / (1.0 + earthE * cosEarth);
			const double earthRm = earthQ * (1.0 + earthE) / (1.0 - earthE * cosEarth);

			if (!std::isfinite(objectRp) || !std::isfinite(objectRm) || !std::isfinite(earthRp) ||
			    !std::isfinite(earthRm))
				return std::nullopt;

			NodalDistances out;
			out.ascendingAu = objectRp - earthRp;
			out.descendingAu = objectRm - earthRm;
			if (objectRp < 0.0 || earthRp < 0.0)
				out.ascendingAu = out.descendingAu;
			else if (objectRm < 0.0 || earthRm < 0.0)
				out.descendingAu = out.ascendingAu;
			return out;
		}

	}  // namespace

	[[nodiscard]] std::optional<EarthOrbitUsefulData> earthOrbitUsefulData(const Orbit& orbit) noexcept
	{
		IEphemerisSource* eph = getDefaultEphemerisSource();
		if (!eph || !eph->isAvailable())
			return std::nullopt;

		EphemerisRecord earth;
		try {
			earth = eph->queryJD(EphemerisPlanet::Earth, orbit.getEpoch());
		} catch (...) {
			return std::nullopt;
		}

		const Vec3D earthVCanonical = earth.V * (1.0 / Constants::GAUSS_K);
		EarthOrbitUsefulData out;
		out.nodes = nodalDistances(orbit.getR(), orbit.getV(), earth.R, earthVCanonical);

		auto earthOrbit = make_orbit_from_states_vectors(StateVectors(earth.R, earthVCanonical), orbit.getEpoch());
		if (earthOrbit) {
			const auto moid = hazard::computeMoid(orbit, *earthOrbit);
			if (moid.isValid())
				out.moidAu = moid.moidAu;
		}
		return out;
	}

	const OrbitProjections& ExportSession::projections()
	{
		if (!projections_)
			projections_ = std::make_shared<const OrbitProjections>(projectOrbit(*context.fitResult));
		return *projections_;
	}

	const OrbitProjection& ExportSession::cartesian()
	{
		const auto& fit = *context.fitResult;
		const auto& state = projections().cartesian;
		if (!state.available())
			throw std::runtime_error("Cannot export a solution without the fit orbit");
		const bool requiresCovariance = context.format == OrbitFileFormat::Oef && fit.finalNonGrav.numFitParams();
		if (!state.hasCovariance() && (requiresCovariance || fit.uncertainty.fitParameterCovariance.size()))
			throw std::invalid_argument("Missing or incompatible fit parameter covariance");
		return state;
	}

	const OrbitProjection& ExportSession::classical()
	{
		const auto& elements = projections().classical;
		if (!elements.available())
			throw std::runtime_error("Cannot export classical elements for this orbit");
		if (context.format == OrbitFileFormat::Oef && !projections().cometary && !elements.hasCovariance() &&
		    projections().output.covariance.size())
			throw std::invalid_argument("Singular KEP covariance chart");
		return elements;
	}

	const OrbitProjection& ExportSession::equinoctial()
	{
		const auto& elements = projections().equinoctial;
		if (!elements.available())
			throw std::runtime_error("Cannot export equinoctial elements for this orbit");
		return elements;
	}

	std::optional<Eigen::MatrixXd> inverseCovariance(const Eigen::MatrixXd& cov, OrbitFileFormat format)
	{
		if (!usableCovariance(cov) || (cov.diagonal().array() <= 0.0).any())
			return std::nullopt;

		// Keep the evaluation order of each on-disk format, including when we symmetrize.
		const Eigen::VectorXd sigma = cov.diagonal().cwiseSqrt();
		const auto scale = [&](const Eigen::MatrixXd& matrix) -> Eigen::MatrixXd {
			if (format == OrbitFileFormat::Readable)
				return sigma.cwiseInverse().asDiagonal() * matrix * sigma.cwiseInverse().asDiagonal();
			Eigen::MatrixXd result(matrix.rows(), matrix.cols());
			for (Eigen::Index r = 0; r < matrix.rows(); ++r)
				for (Eigen::Index c = r; c < matrix.cols(); ++c)
					result(r, c) = result(c, r) = matrix(r, c) / sigma(r) / sigma(c);
			return result;
		};
		Eigen::LLT<Eigen::MatrixXd> cholesky(scale(cov));
		if (cholesky.info() != Eigen::Success)
			return std::nullopt;
		Eigen::MatrixXd inverse = cholesky.solve(Eigen::MatrixXd::Identity(cov.rows(), cov.cols()));
		if (format == OrbitFileFormat::Readable)
			inverse = scale(inverse);
		inverse = (0.5 * (inverse + inverse.transpose())).eval();
		if (format == OrbitFileFormat::Oef)
			inverse = scale(inverse);
		if (!inverse.allFinite())
			return std::nullopt;
		return inverse;
	}

}  // namespace orbital_core::export_detail
