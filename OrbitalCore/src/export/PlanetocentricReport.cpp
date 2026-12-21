#include "ExportInternal.h"
#include "OrbitReaderInternal.h"
#include "ReadableLayout.h"
#include "orbital_core/FitPipeline.h"
#include <cmath>
#include <iomanip>
#include <locale>
#include <stdexcept>

namespace orbital_core::export_detail {
	void writePlanetocentricReport(ExportSession& session, SolutionSnapshot& snapshot, const OrbitView* view)
	{
		const auto title = session.context.objectName + " - planetocentric orbit";
		const auto existing = snapshot.destination / planetocentricFile;
		const auto status = std::filesystem::symlink_status(existing);
		if (std::filesystem::exists(status)) {
			if (!std::filesystem::is_regular_file(status))
				throw std::runtime_error("Expected a regular orbit_planetocentric.txt");
			std::ifstream input(existing);
			const auto matchesLine = [&](std::string_view expected) {
				std::string line;
				if (!std::getline(input, line))
					return false;
				if (line.ends_with('\r'))
					line.pop_back();
				return line == expected;
			};
			if (!matchesLine(std::string("Format: ") + readableOrbitFormatVersion))
				throw std::runtime_error("Unsupported format in orbit_planetocentric.txt");
			if (!matchesLine("") || !matchesLine(title))
				throw std::runtime_error("Refusing to replace an unrelated orbit_planetocentric.txt");
		}
		if (!view || !view->relative) {
			if (std::filesystem::exists(status))
				snapshot.obsolete.emplace_back(planetocentricFile);
			return;
		}
		const auto& fit = *session.context.fitResult;
		const auto& o = *view->relative;
		if (!fit.orbit || o.epochMjd != fit.orbit->epochMjd() ||
		    (o.fitState && (!fit.fitEpochOrbit || o.fitState->epochMjd != fit.fitEpochOrbit->epochMjd())))
			throw std::invalid_argument("Orbit center and solution epochs do not match");
		const auto file = snapshot.staging / planetocentricFile;
		auto os = openTextFile(file);
		os.imbue(std::locale::classic());
		os << "Format: " << readableOrbitFormatVersion << "\n\n"
		   << title << "\nEpoch: MJD " << readableNumber(o.epochMjd) << " TDB\nCenter: " << o.origin()
		   << "; frame: ECLM J2000\n"
		   << "Selection: " << (view->requested ? "manual" : "auto") << "\nGM: " << readableNumber(o.gmKm3PerS2)
		   << " km^3/s^2\n";
		const bool hasCovariance = o.classicalCovariance.size() || (o.equinoctial && o.equinoctialCovariance.size()) ||
		                           (o.fitState && o.fitState->covariance.size());
		writeCovarianceHeader(os, fit, hasCovariance);
		if (const auto& eph = fit.ephemerides; eph && !eph->planetaryName.empty())
			os << "Planetary ephemeris: " << eph->planetaryName << '\n';
		os << "\n"
		   << std::left << std::setw(18) << "Parameter" << std::right << std::setw(26) << "Value" << std::setw(26)
		   << "1-sigma" << "  Unit\n";
		auto row = [&](std::string_view label, OrbitQuantity x, std::string_view unit) {
			os << std::left << std::setw(18) << label << std::right << std::setw(26)
			   << (std::isfinite(x.value) ? readableNumber(x.value) : "-") << std::setw(26)
			   << (std::isfinite(x.sigma) ? readableNumber(x.sigma) : "-") << "  " << unit << '\n';
		};
		const auto& ng = fit.finalNonGrav;
		const auto classical = readable::layout(o.usePeriapsis() ? "cometary" : "keplerian", ng);
		const auto matrix = [&](const FitParameterCovariance& covariance, const readable::Layout& layout,
		                        const char* label) {
			if (!covariance.size()) {
				if (hasCovariance)
					os << '\n' << label << " unavailable\n";
				return;
			}
			if (covariance.rows() != static_cast<Eigen::Index>(layout.names.size()) ||
			    covariance.cols() != covariance.rows())
				throw std::invalid_argument("Planetocentric covariance does not match fitted parameters");
			os << '\n';
			writeReadableMatrix(os, covariance, layout.names, label);
		};
		const std::array elements{o.usePeriapsis() ? o.q : o.a,
		                          o.e,
		                          o.inclination,
		                          o.node,
		                          o.periapsis,
		                          o.usePeriapsis() ? o.trueAnomaly : o.meanAnomaly};
		for (std::size_t i = 0; i < elements.size(); ++i)
			row(classical.names[i], elements[i], i == 0 ? "km" : classical.units[i]);
		for (int i = 0; i < ng.numFitParams(); ++i) {
			OrbitQuantity parameter{ng.fitParameterValue(i)};
			if (session.projections().cartesian.hasCovariance())
				parameter.sigma = session.projections().cartesian.sigmas(6 + i);
			row(classical.names[i + 6], parameter, classical.units[i + 6]);
		}
		if (!o.usePeriapsis())
			row("q", o.q, "km");
		if (o.e.value < 1) {
			row("Q", o.apocenter, "km");
			row("Period", o.period, "days");
		}
		matrix(o.classicalCovariance, classical, "Element covariance matrix:");
		if (o.equinoctial) {
			os << "\nEquinoctial elements\n";
			const auto equ = readable::layout("equinoctial", ng);
			for (std::size_t i = 0; i < o.equinoctial->size(); ++i)
				row(equ.names[i], (*o.equinoctial)[i], i == 0 ? "km" : equ.units[i]);
			matrix(o.equinoctialCovariance, equ, "Equinoctial covariance matrix:");
		}
		const auto& dynamics = o.dynamics;
		os << "\nPlanetocentric dynamics at epoch\n"
		   << "Two-body energy: " << readableNumber(dynamics.energyKm2PerS2()) << " km^2/s^2\n"
		   << "Binding status (two-body): " << dynamics.bindingStatus() << '\n'
		   << "Hill radius: " << readableNumber(dynamics.hillRadiusKm()) << " km\n"
		   << "Distance / Hill radius: " << readableNumber(dynamics.hillRatio()) << '\n';
		if (const auto& state = o.fitState) {
			os << "\nState vector at fit epoch: MJD " << readableNumber(state->epochMjd) << " TDB\n";
			const auto cartesian = readable::layout("cartesian", ng);
			for (std::size_t i = 0; i < state->components.size(); ++i)
				row(cartesian.names[i], state->components[i], i < 3 ? "km" : "km/s");
			matrix(state->covariance, cartesian, "Cartesian covariance matrix:");
		}
		os.close();
		session.report.files.push_back(file);
	}
}  // namespace orbital_core::export_detail

namespace orbital_core {
	void Exporter::updateOrbitView(const FitPipelineResult& result, const std::filesystem::path& directory,
	                               const OrbitView& view)
	{
		using namespace export_detail;
		if (activeOrbitFileFormat != OrbitFileFormat::Readable)
			return;
		if (view.heliocentric && !view.heliocentric->matches(result.fit))
			throw std::invalid_argument("Orbit view belongs to a different fit");
		saveBatch(directory, [&](SolutionSnapshot& snapshot, ExportReport& report) {
			const auto context = ExportContext::fromFit(result);
			ExportSession session(context, snapshot.staging, report, view.heliocentric);
			if (!orbit_reader::matchesReadableSolution(directory, context.objectName, result.fit,
			                                           session.projections()))
				throw std::runtime_error("The saved solution has changed. Re-solve before updating its orbit center.");
			writePlanetocentricReport(session, snapshot, &view);
		});
	}
}  // namespace orbital_core
