#include "ExportInternal.h"
#include "OefLayout.h"
#include "OefCoordinates.h"
#include "orbital_core/Constants.h"
#include "orbital_core/CometaryCoordinates.h"
#include "orbital_core/StateVectors.h"
#include "orbital_core/Types.h"
#include "orbital_core/hazard/PhaClassifier.h"
#include "hazard/LovCoordinateChart.h"
#include "hazard/CloseApproachKinematics.h"
#include "orbital_core/uncertainty/CovarianceDiagnostics.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace orbital_core::export_detail {
	namespace {
		[[nodiscard]] std::string objectDesignator(const ExportContext& context)
		{
			return sanitizePathPart(context.objectName);
		}

		void writeOefHeader(std::ostream& os, const NonGravModel& ng)
		{
			os << "format  = '" << (oef::requiresExtension(ng) ? "OC-OEF1.0" : "OEF2.0") << "'       ! file format\n";
			os << "rectype = 'ML'           ! record type (1L/ML)\n";
			os << "refsys  = ECLM J2000     ! default reference system\n";
			if (oef::requiresExtension(ng))
				os << "! Core extension: this force law is not supported by standard OEF\n";
			auto configured = ng;
			configured.setEnabled(true);
			os << "! OC_NG 3 " << static_cast<int>(ng.model()) << ' ' << ng.enabled() << ' '
			   << static_cast<int>(configured.fitParameterMask()) << std::setprecision(17) << ' ' << ng.A1() << ' '
			   << ng.A2() << ' ' << ng.A3() << ' ' << ng.DT() << '\n';
			os << "END_OF_HEADER\n";
		}

		void writeMagnitudeLine(std::ostream& os, ExportSession& session)
		{
			const auto h = session.absoluteMagnitude();
			os << " MAG " << std::fixed << std::setprecision(3) << std::setw(7) << h.value_or(99.999) << std::setw(7)
			   << session.context.photometry.asteroidG << '\n'
			   << std::defaultfloat << std::setprecision(17);
		}

		void writeLspLine(std::ostream& os, const FitResult& fit)
		{
			const auto spec = oef::layout(fit.finalNonGrav);
			os << "! Non-gravitational parameters: model used, number of model parameters, dimension\n";
			os << " LSP   " << spec.model << "  " << spec.values.size() << "    " << spec.scales.size();
			for (int slot : spec.solved)
				os << ' ' << slot;
			os << '\n';
			if (!spec.values.empty()) {
				os << " NGR" << std::scientific << std::setprecision(17);
				for (double value : spec.values)
					os << ' ' << value;
				os << '\n' << std::defaultfloat << std::setprecision(17);
			}
		}

		void writeOefScientific(std::ostream& os, double value, int width = 25, int precision = 16);

		void writeKeplerianUsefulData(std::ostream& os, const Orbit& orbit, ExportSession& session)
		{
			const auto& fit = *session.context.fitResult;
			os << "! PERIHELION ";
			writeOefScientific(os, orbit.getPerigee(), 23);
			os << '\n';
			os << "! APHELION ";
			writeOefScientific(os, orbit.getApogee(), 23);
			os << '\n';

			const auto earthData = earthOrbitUsefulData(orbit);
			if (earthData && earthData->nodes) {
				os << "! ANODE ";
				writeOefScientific(os, earthData->nodes->ascendingAu, 23);
				os << '\n';
				os << "! DNODE ";
				writeOefScientific(os, earthData->nodes->descendingAu, 23);
				os << '\n';
			}
			if (earthData && std::isfinite(earthData->moidAu)) {
				os << "! MOID ";
				writeOefScientific(os, earthData->moidAu, 23);
				os << '\n';
			}

			os << "! PERIOD ";
			writeOefScientific(os, orbit.getOrbitalPeriod(), 23);
			os << '\n';

			const double h = session.absoluteMagnitude().value_or(std::numeric_limits<double>::quiet_NaN());
			const double moid = earthData ? earthData->moidAu : std::numeric_limits<double>::quiet_NaN();
			const auto pha = hazard::classifyPha(!session.context.cometPhotometry, h, moid);
			if (pha == hazard::PhaStatus::Pha || pha == hazard::PhaStatus::NotPha)
				os << "! PHA " << (pha == hazard::PhaStatus::Pha ? 'T' : 'F') << '\n';

			const double vInf = hazard::circularEarthVInfinityKmS(orbit);
			if (std::isfinite(vInf)) {
				os << "! VINFTY ";
				writeOefScientific(os, vInf, 23);
				os << '\n';
			}

			if (std::isfinite(fit.uncertainty.orbitQualityU)) {
				std::ostringstream uLine;
				uLine << std::fixed << std::setprecision(1) << fit.uncertainty.orbitQualityU;
				os << "! U_PAR " << uLine.str() << '\n';
			}
		}

		template <class Matrix>
		void writeUpperTriangular(std::ostream& os, const char* tag, const Matrix& matrix)
		{
			std::vector<double> values;
			values.reserve(static_cast<std::size_t>(matrix.rows() * (matrix.rows() + 1) / 2));
			for (Eigen::Index r = 0; r < matrix.rows(); ++r) {
				for (Eigen::Index c = r; c < matrix.cols(); ++c)
					values.push_back(matrix(r, c));
			}

			const auto oldFlags = os.flags();
			const auto oldPrecision = os.precision();
			os << std::uppercase << std::scientific << std::setprecision(15);
			for (std::size_t i = 0; i < values.size(); i += 3) {
				os << ' ' << tag;
				const std::size_t end = std::min(i + 3, values.size());
				for (std::size_t j = i; j < end; ++j)
					os << ' ' << std::setw(23) << values[j];
				os << '\n';
			}
			os.flags(oldFlags);
			os.precision(oldPrecision);
		}

		template <class Matrix>
		void writeRmsLine(std::ostream& os, const Matrix& cov)
		{
			if (!usableCovariance(cov))
				return;

			const auto oldFlags = os.flags();
			const auto oldPrecision = os.precision();
			os << "! RMS ";
			os << std::uppercase << std::scientific << std::setprecision(5);
			for (Eigen::Index i = 0; i < cov.rows(); ++i) {
				const double variance = cov(i, i);
				os << ' ' << std::setw(13) << (variance > 0.0 ? std::sqrt(variance) : 0.0);
			}
			os << '\n';
			os.flags(oldFlags);
			os.precision(oldPrecision);
		}

		template <class Matrix>
		void writeNormalFromCovariance(std::ostream& os, const Matrix& cov)
		{
			if (const auto inverse = inverseCovariance(cov, OrbitFileFormat::Oef))
				writeUpperTriangular(os, "NOR", *inverse);
		}

		template <class Matrix>
		void writeCovarianceAndNormal(std::ostream& os, const Matrix& cov)
		{
			if (!usableCovariance(cov))
				return;

			writeRmsLine(os, cov);
			writeUpperTriangular(os, "COV", cov);
			writeNormalFromCovariance(os, cov);
		}

		void writeOefScientific(std::ostream& os, double value, int width, int precision)
		{
			const auto oldFlags = os.flags();
			const auto oldPrecision = os.precision();
			os << std::uppercase << std::scientific << std::setprecision(precision) << std::setw(width) << value;
			os.flags(oldFlags);
			os.precision(oldPrecision);
		}

		void writeOefFixed(std::ostream& os, double value, int width = 19, int precision = 13)
		{
			const auto oldFlags = os.flags();
			const auto oldPrecision = os.precision();
			os << std::fixed << std::setprecision(precision) << std::setw(width) << value;
			os.flags(oldFlags);
			os.precision(oldPrecision);
		}

		void writeOefMjd(std::ostream& os, double mjdTdb)
		{
			const auto oldFlags = os.flags();
			const auto oldPrecision = os.precision();
			os << " MJD" << std::fixed << std::setprecision(12) << std::setw(23) << mjdTdb << " TDB\n";
			os.flags(oldFlags);
			os.precision(oldPrecision);
		}

		void writeCartesianOefValues(std::ostream& os, const Vec3D& r, const Vec3D& v)
		{
			os << " CAR";
			writeOefScientific(os, r.x);
			writeOefScientific(os, r.y);
			writeOefScientific(os, r.z);
			writeOefScientific(os, v.x);
			writeOefScientific(os, v.y);
			writeOefScientific(os, v.z);
			os << '\n';
		}

		void writeEquinoctialOefValues(std::ostream& os, const Eigen::VectorXd& values)
		{
			os << " EQU";
			writeOefScientific(os, values(0));
			writeOefScientific(os, values(1));
			writeOefScientific(os, values(2));
			writeOefScientific(os, values(3));
			writeOefScientific(os, values(4));
			writeOefScientific(os, values(5));
			os << '\n';
		}

		void writeKeplerianOefValues(std::ostream& os, const Eigen::VectorXd& values)
		{
			os << " KEP";
			writeOefScientific(os, values(0));
			writeOefScientific(os, values(1));
			writeOefFixed(os, values(2), 18, 13);
			writeOefFixed(os, values(3), 18, 13);
			writeOefFixed(os, values(4), 18, 13);
			writeOefScientific(os, values(5), 25, 16);
			os << '\n';
		}

		void writeCometaryOefValues(std::ostream& os, const Eigen::VectorXd& values)
		{
			os << " COT";
			writeOefScientific(os, values(0));
			writeOefScientific(os, values(1));
			for (int i = 2; i < 6; ++i)
				writeOefFixed(os, values(i), 18, 13);
			os << '\n';
		}

		[[nodiscard]] Eigen::VectorXd equinoctialValuesForOef(const Orbit& orbit, const NonGravModel& ng)
		{
			auto coordinates = hazard::equinoctialCoordinates(orbit, ng);
			if (!coordinates)
				throw std::runtime_error("cannot export EQU for an unsupported Cartesian state");
			Eigen::VectorXd out = *coordinates;
			out(5) = Convertors::radiansToDegrees(out(5));
			return out;
		}

		template <class Matrix>
		void writeEigenAndWeakAxis(std::ostream& os, const Matrix& cov)
		{
			if (!usableCovariance(cov))
				return;

			const auto spectrum = uncertainty::covarianceSpectrum(cov);
			if (!spectrum)
				return;

			const auto oldFlags = os.flags();
			const auto oldPrecision = os.precision();
			os << std::uppercase << std::scientific << std::setprecision(5);
			os << "! EIG ";
			for (Eigen::Index i = 0; i < spectrum->signedSigmas.size(); ++i) {
				os << ' ' << std::setw(13) << spectrum->signedSigmas(i);
			}
			os << '\n';

			os << std::fixed << std::setprecision(5);
			os << "! WEA ";
			for (Eigen::Index i = 0; i < spectrum->weakDirection.size(); ++i)
				os << ' ' << std::setw(9) << spectrum->weakDirection(i);
			os << '\n';
			os.flags(oldFlags);
			os.precision(oldPrecision);
		}

	}  // namespace

	void writeCartesianOef(ExportSession& session)
	{
		const auto& context = session.context;
		const auto file = session.directory / oefFiles.cartesian;
		if (std::ranges::find(session.report.files, file) != session.report.files.end())
			return;
		auto os = openTextFile(file);
		const FitResult& fit = *context.fitResult;
		const Orbit_p& orbit = exportStateOrbit(fit);
		if (!orbit)
			throw std::runtime_error("cannot export cartesian OEF without orbit");

		const Vec3D r = orbit->getR();
		const Vec3D v = orbit->getV() * Constants::GAUSS_K;

		writeOefHeader(os, fit.finalNonGrav);
		os << objectDesignator(context) << '\n';
		os << "! Cartesian state: x, y, z [AU], vx, vy, vz [AU/day]\n";
		writeCartesianOefValues(os, r, v);
		writeOefMjd(os, orbit->epochMjd());
		writeMagnitudeLine(os, session);
		writeLspLine(os, fit);
		writeCovarianceAndNormal(os, oef::scaledCovariance(physicalCovarianceForExport(fit), fit.finalNonGrav));

		os.close();
		session.report.files.push_back(file);
	}

	void writeEquinoctialOef(ExportSession& session)
	{
		const auto& context = session.context;
		const auto file = session.directory / oefFiles.equinoctial;
		auto os = openTextFile(file);
		const FitResult& fit = *context.fitResult;
		const Orbit_p& orbit = exportStateOrbit(fit);
		if (!orbit)
			throw std::runtime_error("cannot export equinoctial OEF without orbit");

		const Eigen::VectorXd values = equinoctialValuesForOef(*orbit, fit.finalNonGrav);
		const FitParameterCovariance physicalCov = physicalCovarianceForExport(fit);
		const auto covRadians = equinoctialCovarianceRadians(*orbit, physicalCov, fit.finalNonGrav);

		writeOefHeader(os, fit.finalNonGrav);
		os << objectDesignator(context) << '\n';
		os << "! Equinoctial elements: a, e*sin(LP), e*cos(LP), tan(i/2)*sin(LN), tan(i/2)*cos(LN), mean long.\n";
		writeEquinoctialOefValues(os, values);
		writeOefMjd(os, orbit->epochMjd());
		writeMagnitudeLine(os, session);
		writeLspLine(os, fit);
		if (covRadians) {
			Eigen::MatrixXd cov = oef::scaledCovariance(*covRadians, fit.finalNonGrav);
			Eigen::VectorXd dummy = Eigen::VectorXd::Zero(cov.rows());
			scaleAngleCoordinatesToDegrees(dummy, &cov, 5, 5);
			writeRmsLine(os, cov);
			writeEigenAndWeakAxis(os, oef::scaledCovariance(*covRadians, fit.finalNonGrav));
			writeUpperTriangular(os, "COV", cov);
			writeNormalFromCovariance(os, cov);
		}

		os.close();
		session.report.files.push_back(file);
	}

	void writeKeplerianOef(ExportSession& session)
	{
		const auto& context = session.context;
		const auto file = session.directory / oefFiles.keplerian;
		auto os = openTextFile(file);
		const FitResult& fit = *context.fitResult;
		const Orbit_p& orbit = exportStateOrbit(fit);
		if (!orbit)
			throw std::runtime_error("cannot export keplerian OEF without orbit");

		const auto radians = hazard::keplerianCoordinates(*orbit, fit.finalNonGrav);
		if (!radians)
			throw std::runtime_error("cannot export keplerian OEF for this orbit");
		Eigen::VectorXd values = *radians;
		scaleAngleCoordinatesToDegrees(values, nullptr, 2, 5);

		const FitParameterCovariance physicalCov = physicalCovarianceForExport(fit);
		std::optional<Eigen::MatrixXd> cov;
		if (usableCovariance(physicalCov)) {
			const auto jacobian = oef::physicalToKeplerianJacobian(*radians);
			cov = jacobian * physicalCov * jacobian.transpose();
			*cov = (0.5 * (*cov + cov->transpose())).eval();
			Eigen::VectorXd dummy = Eigen::VectorXd::Zero(cov->rows());
			scaleAngleCoordinatesToDegrees(dummy, &*cov, 2, 5);
		}

		writeOefHeader(os, fit.finalNonGrav);
		os << objectDesignator(context) << '\n';
		os << "! Keplerian elements: a, e, i, long. node, arg. peric., mean anomaly\n";
		writeKeplerianOefValues(os, values);
		writeOefMjd(os, orbit->epochMjd());
		writeMagnitudeLine(os, session);
		writeLspLine(os, fit);
		writeKeplerianUsefulData(os, *orbit, session);
		if (cov)
			writeCovarianceAndNormal(os, oef::scaledCovariance(*cov, fit.finalNonGrav));

		os.close();
		session.report.files.push_back(file);
	}

	void writeCometaryOef(ExportSession& session)
	{
		const auto& context = session.context;
		const FitResult& fit = *context.fitResult;
		const Orbit_p& orbit = exportStateOrbit(fit);
		if (!orbit)
			throw std::runtime_error("cannot export cometary OEF without orbit");

		const auto radians = hazard::cometaryCoordinates(*orbit, fit.finalNonGrav);
		if (!radians || radians->size() < 6 || !radians->allFinite())
			throw std::runtime_error("cannot export COT for an unsupported Cartesian state");
		Eigen::VectorXd values = *radians;
		scaleAngleCoordinatesToDegrees(values, nullptr, 2, 5);

		const FitParameterCovariance physicalCov = physicalCovarianceForExport(fit);
		std::optional<Eigen::MatrixXd> cov;
		if (usableCovariance(physicalCov)) {
			auto chart = hazard::makeCometaryLovChart(*orbit, physicalCov, fit.finalNonGrav);
			if (chart.valid && chart.coordinateCovariance.rows() == values.size() &&
			    usableCovariance(chart.coordinateCovariance)) {
				cov = std::move(chart.coordinateCovariance);
				Eigen::VectorXd dummy = Eigen::VectorXd::Zero(cov->rows());
				scaleAngleCoordinatesToDegrees(dummy, &*cov, 2, 5);
			}
		}

		const auto file = session.directory / oefFiles.cometary;
		auto os = openTextFile(file);
		writeOefHeader(os, fit.finalNonGrav);
		os << objectDesignator(context) << '\n';
		os << "! Cometary elements: q [AU], e, i, long. node, arg. peric., true anomaly [deg]\n";
		writeCometaryOefValues(os, values);
		writeOefMjd(os, orbit->epochMjd());
		writeMagnitudeLine(os, session);
		writeLspLine(os, fit);
		if (cov && cov->allFinite()) {
			*cov = oef::scaledCovariance(*cov, fit.finalNonGrav);
			if ((cov->diagonal().array() >= 0.0).all())
				writeRmsLine(os, *cov);
			writeUpperTriangular(os, "COV", *cov);
			writeNormalFromCovariance(os, *cov);
		} else {
			os << "! COVARIANCE_UNAVAILABLE\n";
		}
		os.close();
		session.report.files.push_back(file);
	}

	void writeOefElements(ExportSession& session)
	{
		const auto& context = session.context;
		const Orbit_p& orbit = exportStateOrbit(*context.fitResult);
		if (orbit && cometary::usesCometaryElements(orbit->getExcentricity())) {
			writeCartesianOef(session);
			writeCometaryOef(session);
			return;
		}
		writeEquinoctialOef(session);
		writeKeplerianOef(session);
	}

}  // namespace orbital_core::export_detail
