#include "ExportInternal.h"
#include "ReadableLayout.h"
#include "OefCoordinates.h"
#include "orbital_core/Constants.h"
#include "orbital_core/CometaryCoordinates.h"
#include "orbital_core/IEphemerisSource.h"
#include "orbital_core/StateVectors.h"
#include "orbital_core/TimeScale.h"
#include "orbital_core/Types.h"
#include "orbital_core/hazard/PhaClassifier.h"
#include "hazard/LovCoordinateChart.h"
#include "hazard/CloseApproachKinematics.h"
#include "orbital_core/uncertainty/CovarianceDiagnostics.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace orbital_core::export_detail {
	namespace {
		[[nodiscard]] const char* readableModelName(NgModel model)
		{
			switch (model) {
				case NgModel::None:
					return "none";
				case NgModel::MarsdenH2O:
					return "Marsden H2O";
				case NgModel::MarsdenCO:
					return "Marsden CO";
				case NgModel::InverseSquare:
					return "inverse-square";
				case NgModel::Yarkovsky:
					return "Yarkovsky";
			}
			throw std::invalid_argument("Unknown non-gravitational model");
		}

		[[nodiscard]] std::string readableDecimal(double value)
		{
			auto result = readableNumber(value);
			if (result.find_first_of(".eE") == std::string::npos)
				result += ".0";
			return result;
		}

		void writeMagnitude(std::ostream& os, const char* label, const char* symbol, const auto& photo,
		                    const std::optional<double>& orbital)
		{
			if (!photo.absoluteMagnitude || !std::isfinite(*photo.absoluteMagnitude))
				return;
			const auto flags = os.flags();
			const auto precision = os.precision();
			os << label << ": " << std::fixed << std::setprecision(2) << *photo.absoluteMagnitude << " mag\n";
			os << std::defaultfloat << std::setprecision(3);
			if (const auto sigma = photo.measurementSigma; sigma && std::isfinite(*sigma) && *sigma >= 0.0)
				os << symbol << " sigma (photometric): " << *sigma << " mag\n";
			if (orbital && std::isfinite(*orbital) && *orbital >= 0.0)
				os << symbol << " sigma (orbit): " << *orbital << " mag\n";
			os.flags(flags);
			os.precision(precision);
		}

		void writeReadableHeader(std::ostream& os, ExportSession& session, const Orbit& orbit, std::string_view type)
		{
			const auto& context = session.context;
			const auto& fit = *context.fitResult;
			os << "Format: " << readableOrbitFormatVersion << "\n\n"
			   << context.objectName << " - " << type << " orbit\n"
			   << "Epoch: MJD " << readableNumber(orbit.epochMjd()) << " TDB\n";
			os << "Center: Sun; frame: ECLM J2000\n"
			   << "Covariance: objective-scaled; covariance objective scale: "
			   << readableNumber(fit.uncertainty.covarianceObjectiveScale) << '\n';
			if (fit.ephemerides) {
				const auto& eph = *fit.ephemerides;
				if (!eph.planetaryName.empty()) {
					os << "Planetary ephemeris: " << eph.planetaryName;
					if (!eph.planetaryFile.empty())
						os << " (" << eph.planetaryFile << ')';
					os << '\n';
				} else
					os << "Planetary ephemeris: not loaded\n";
				if (!eph.asteroidFile.empty())
					os << "Asteroid ephemeris: " << eph.asteroidFile
					   << (eph.asteroidUsed ? " (used)\n" : " (loaded, not used)\n");
				else
					os << "Asteroid ephemeris: not loaded\n";
			}
			const auto& ng = fit.finalNonGrav;
			if (ng.enabled()) {
				os << "Non-gravitational model: " << readableModelName(ng.model()) << "; fitted: ";
				if (ng.numFitParams() == 0)
					os << "none";
				const auto mask = ng.fitParameterMask();
				const char* separator = "";
				for (const auto& field : readable::ngFields) {
					if (hasNgParameter(mask, field.mask)) {
						os << separator << field.name;
						separator = ", ";
					}
				}
				os << '\n';
				const std::array values{ng.A1(), ng.A2(), ng.A3(), ng.DT()};
				for (std::size_t i = 0; i < values.size(); ++i) {
					const auto& field = readable::ngFields[i];
					os << field.name << ": " << values[i] << ' ' << field.unit
					   << (hasNgParameter(mask, field.mask) ? " (fitted)\n" : " (fixed or inactive)\n");
				}
			}
			if (!context.cometPhotometry) {
				const auto& photo = session.asteroid();
				writeMagnitude(os, "Absolute magnitude H", "H", photo, fit.uncertainty.absoluteMagnitudeOrbitSigma);
				os << "Photometric slope G: " << readableNumber(context.photometry.asteroidG) << '\n';
			} else {
				const auto& photo = session.comet();
				writeMagnitude(os, "M1", "M1", photo.total, fit.uncertainty.cometTotalMagnitudeOrbitSigma);
				writeMagnitude(os, "M2", "M2", photo.nuclear, fit.uncertainty.cometNuclearMagnitudeOrbitSigma);
				os << "Comet photometry: K1=" << readableDecimal(context.photometry.cometK1)
				   << "; K2=" << readableDecimal(context.photometry.cometK2)
				   << "; phase coefficient=" << readableDecimal(context.photometry.cometNuclearPhaseCoefficient)
				   << '\n';
			}
			os << '\n';
		}

		void writeReadableMatrix(std::ostream& os, const Eigen::MatrixXd& matrix, const std::vector<std::string>& names,
		                         const char* title)
		{
			os << title << "\n";
			os << std::setw(16) << "";
			for (const auto& name : names)
				os << std::setw(26) << name;
			os << '\n';
			for (Eigen::Index row = 0; row < matrix.rows(); ++row) {
				os << std::left << std::setw(16) << names.at(static_cast<std::size_t>(row)) << std::right;
				for (Eigen::Index col = 0; col < matrix.cols(); ++col)
					os << std::setw(26) << matrix(row, col);
				os << '\n';
			}
			os << '\n';
		}

		void writeReadableParameters(std::ostream& os, const Orbit& orbit, const Eigen::VectorXd& values,
		                             const std::optional<Eigen::MatrixXd>& covariance,
		                             const std::vector<std::string>& names, const std::vector<std::string>& units)
		{
			const bool hasCovariance = covariance && covariance->rows() == values.size() &&
			                           covariance->cols() == values.size() && usableCovariance(*covariance);
			os << std::left << std::setw(18) << "Parameter" << std::right << std::setw(26) << "Value" << std::setw(26)
			   << "1-sigma" << "  Unit\n";
			for (Eigen::Index i = 0; i < values.size(); ++i) {
				os << std::left << std::setw(18) << names.at(static_cast<std::size_t>(i)) << std::right << std::setw(26)
				   << values(i);
				if (hasCovariance && (*covariance)(i, i) >= 0.0)
					os << std::setw(26) << std::sqrt((*covariance)(i, i));
				else
					os << std::setw(26) << "unavailable";
				os << "  " << units.at(static_cast<std::size_t>(i)) << '\n';
			}
			if (orbit.getExcentricity() > 0.0 && std::isfinite(orbit.getExcentricity()) &&
			    orbit.getTimeOfPerihelion() > 0.0 && std::isfinite(orbit.getTimeOfPerihelion()))
				os << "\nTp: MJD " << readableNumber(time::mjdFromJd(orbit.getTimeOfPerihelion()))
				   << " TDB (osculating)\n";
			if (!hasCovariance) {
				os << "\nCovariance: unavailable\n";
				return;
			}
			os << "\nMatrix order and units:\n";
			for (std::size_t i = 0; i < names.size(); ++i)
				os << names[i] << " [" << units[i] << "]\n";
			os << '\n';
			writeReadableMatrix(os, *covariance, names, "Objective-scaled covariance matrix:");
			if (const auto spectrum = uncertainty::covarianceSpectrum(*covariance)) {
				os << "Covariance modes\n"
				      "Modes and weak direction depend on the displayed parameters and units.\n"
				   << std::left << std::setw(12) << "Mode" << std::right << std::setw(32)
				   << "Signed sqrt(abs(eigenvalue))" << '\n';
				for (Eigen::Index i = 0; i < spectrum->signedSigmas.size(); ++i) {
					os << std::left << std::setw(12) << i + 1 << std::right << std::setw(32)
					   << spectrum->signedSigmas(i);
					if (i + 1 == spectrum->signedSigmas.size())
						os << "  largest eigenvalue";
					os << '\n';
				}
				os << "\nWeak direction\n"
				   << std::left << std::setw(18) << "Parameter" << std::right << std::setw(26) << "Component" << '\n';
				for (Eigen::Index i = 0; i < spectrum->weakDirection.size(); ++i)
					os << std::left << std::setw(18) << names.at(static_cast<std::size_t>(i)) << std::right
					   << std::setw(26) << spectrum->weakDirection(i) << '\n';
				os << '\n';
			}
			if (const auto inverse = inverseCovariance(*covariance, OrbitFileFormat::Readable))
				writeReadableMatrix(os, *inverse, names, "Inverse of the objective-scaled covariance matrix:");
			else
				os << "Inverse of the objective-scaled covariance matrix: unavailable\n";
		}

		void writeReadableOrbit(ExportSession& session, const std::string& type)
		{
			const auto& context = session.context;
			const auto& fit = *context.fitResult;
			const auto& ng = fit.finalNonGrav;
			const auto [filename, names, units] = readable::layout(type, ng);
			const auto file = session.directory / filename;
			if (std::ranges::find(session.report.files, file) != session.report.files.end())
				return;
			const auto& state = exportStateOrbit(fit);
			if (!state)
				throw std::runtime_error("Cannot export a solution without an orbit");
			const auto& orbit = *state;
			Eigen::VectorXd values;
			std::optional<Eigen::MatrixXd> cov;
			const FitParameterCovariance physical = physicalCovarianceForExport(fit);
			if (physical.rows() != static_cast<Eigen::Index>(names.size()))
				throw std::invalid_argument("Covariance does not match the fitted parameter layout");
			if (type == "cartesian") {
				values.resize(6 + ng.numFitParams());
				const auto r = orbit.getR();
				const auto v = orbit.getV() * Constants::GAUSS_K;
				values.head(6) << r.x, r.y, r.z, v.x, v.y, v.z;
				for (int i = 0; i < ng.numFitParams(); ++i)
					values(6 + i) = ng.fitParameterValue(i);
				if (usableCovariance(physical))
					cov = physical;
			} else if (type == "equinoctial") {
				const auto radians = hazard::equinoctialCoordinates(orbit, ng);
				if (!radians)
					throw std::runtime_error("Cannot export equinoctial elements");
				values = *radians;
				if (usableCovariance(physical))
					cov = equinoctialCovarianceRadians(orbit, physical, ng);
			} else if (type == "keplerian") {
				const auto radians = hazard::keplerianCoordinates(orbit, ng);
				if (!radians)
					throw std::runtime_error("Cannot export Keplerian elements");
				values = *radians;
				if (usableCovariance(physical)) {
					const auto jac = oef::physicalToKeplerianJacobian(values);
					cov = (jac * physical * jac.transpose()).eval();
					*cov = (0.5 * (*cov + cov->transpose())).eval();
				}
			} else {
				const auto radians = hazard::cometaryCoordinates(orbit, ng);
				if (!radians)
					throw std::runtime_error("Cannot export cometary elements");
				values = *radians;
				if (usableCovariance(physical)) {
					auto chart = hazard::makeCometaryLovChart(orbit, physical, ng);
					if (chart.valid && usableCovariance(chart.coordinateCovariance))
						cov = std::move(chart.coordinateCovariance);
				}
			}
			if (type != "cartesian")
				scaleAngleCoordinatesToDegrees(values, cov ? &*cov : nullptr, type == "equinoctial" ? 5 : 2, 5);
			auto os = openTextFile(file);
			os.imbue(std::locale::classic());
			os << std::scientific << std::setprecision(16);
			writeReadableHeader(os, session, orbit, type);
			if (type == "keplerian" || type == "cometary")
				os << "Elements are instantaneous osculating two-body values.\n\n";
			writeReadableParameters(os, orbit, values, cov, names, units);
			if (type == "keplerian") {
				const auto numberRow = [&](const char* label, double value, int digits, const char* unit) {
					os << std::left << std::setw(40) << label << std::right << std::fixed << std::setprecision(digits)
					   << value;
					if (*unit)
						os << ' ' << unit;
					os << '\n';
				};
				os << "Additional orbital quantities:\n";
				const double perihelion = orbit.getPerigee();
				const double aphelion = orbit.getApogee();
				numberRow("Perihelion distance (q):", perihelion, 8, "AU");
				numberRow("Aphelion distance (Q):", aphelion, 8, "AU");
				numberRow("Osculating period (P):", orbit.getOrbitalPeriod(), 4, "days");
				if (const auto tisserand = jupiterTisserandParameter(orbit))
					numberRow("Tisserand parameter (Jupiter, T_J):", *tisserand, 6, "");
				const auto earth = earthOrbitUsefulData(orbit);
				if (earth && earth->nodes) {
					numberRow("Ascending-node radial difference:", earth->nodes->ascendingAu, 8, "AU");
					numberRow("Descending-node radial difference:", earth->nodes->descendingAu, 8, "AU");
				}
				if (earth && std::isfinite(earth->moidAu)) {
					numberRow("Earth MOID:", earth->moidAu, 8, "AU");
					const auto h = session.absoluteMagnitude();
					const auto pha = hazard::classifyPha(
					    !context.cometPhotometry, h.value_or(std::numeric_limits<double>::quiet_NaN()), earth->moidAu);
					if (pha == hazard::PhaStatus::Pha || pha == hazard::PhaStatus::NotPha)
						os << std::left << std::setw(40)
						   << "Potentially hazardous:" << (pha == hazard::PhaStatus::Pha ? "yes" : "no") << '\n';
				}
				const double vinf = hazard::circularEarthVInfinityKmS(orbit);
				if (std::isfinite(vinf)) {
					if (perihelion <= 1.0 && aphelion >= 1.0)
						numberRow("Approximate Earth-relative v-infinity:", vinf, 3, "km/s");
					else
						os << std::left << std::setw(40) << "Approximate Earth-relative v-infinity:"
						   << "not applicable\n";
				}
				if (std::isfinite(fit.uncertainty.orbitQualityU))
					os << std::left << std::setw(40)
					   << "Orbit quality U:" << static_cast<int>(fit.uncertainty.orbitQualityU) << '\n';
			}
			os.close();
			session.report.files.push_back(file);
		}

	}  // namespace

	void writeReadableElements(ExportSession& session)
	{
		const auto& orbit = exportStateOrbit(*session.context.fitResult);
		if (!orbit)
			throw std::runtime_error("Cannot export a solution without an orbit");
		if (cometary::usesCometaryElements(orbit->getExcentricity())) {
			writeReadableOrbit(session, "cartesian");
			writeReadableOrbit(session, "cometary");
		} else {
			writeReadableOrbit(session, "equinoctial");
			writeReadableOrbit(session, "keplerian");
		}
	}

	void writeReadableCartesian(ExportSession& session) { writeReadableOrbit(session, "cartesian"); }
}  // namespace orbital_core::export_detail
