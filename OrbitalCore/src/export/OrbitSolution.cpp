#include "OrbitReaderInternal.h"
#include "orbital_core/OrbitFileFormat.h"
#include "orbital_core/TimeScale.h"
#include "hazard/LovCoordinateChart.h"
#include "uncertainty/ElementJacobian.h"
#include <Eigen/Cholesky>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <locale>
#include <sstream>
#include <stdexcept>

namespace orbital_core::orbit_reader {
	Rows readRows(std::istream& stream, void (*prepareLine)(std::string&))
	{
		Rows rows;
		for (std::string line; std::getline(stream, line);) {
			if (prepareLine)
				prepareLine(line);
			std::istringstream input(line);
			input.imbue(std::locale::classic());
			std::vector<std::string> row;
			for (std::string token; input >> token;)
				row.push_back(std::move(token));
			if (!row.empty())
				rows.push_back(std::move(row));
		}
		if (stream.bad())
			throw std::runtime_error("Cannot finish reading solution file");
		return rows;
	}

	double number(std::string token)
	{
		std::replace(token.begin(), token.end(), 'D', 'E');
		std::replace(token.begin(), token.end(), 'd', 'e');
		std::istringstream input(token);
		input.imbue(std::locale::classic());
		double value;
		if (!(input >> value) || !input.eof() || !std::isfinite(value))
			throw std::invalid_argument("Invalid solution number: " + token);
		return value;
	}

	const std::vector<std::string>& required(const Rows& rows, const std::string& tag, std::size_t size)
	{
		const std::vector<std::string>* found = nullptr;
		for (const auto& row : rows) {
			if (row[0] != tag)
				continue;
			if (found || (size && row.size() != size))
				throw std::invalid_argument("Duplicate or malformed solution field: " + tag);
			found = &row;
		}
		if (!found)
			throw std::invalid_argument("Missing solution field: " + tag);
		return *found;
	}

	void validateCovariance(const FitParameterCovariance& covariance)
	{
		if (covariance.rows() < 6 || covariance.rows() > 10 || covariance.rows() != covariance.cols() ||
		    !covariance.allFinite() || (covariance.diagonal().array() <= 0).any())
			throw std::invalid_argument("Invalid solution covariance dimensions or diagonal");
		const Eigen::VectorXd sigma = covariance.diagonal().cwiseSqrt();
		const Eigen::MatrixXd correlation = covariance.cwiseQuotient(sigma * sigma.transpose());
		if ((correlation - correlation.transpose()).cwiseAbs().maxCoeff() > 1e-12 ||
		    Eigen::LLT<Eigen::MatrixXd>(correlation).info() != Eigen::Success)
			throw std::invalid_argument("Solution covariance is not symmetric positive definite");
	}

	bool contains(const Rows& rows, const std::string& tag)
	{
		return std::ranges::any_of(rows, [&](const auto& row) { return row[0] == tag; });
	}

	void toCartesian(OrbitSolution& result, Eigen::VectorXd& values, double mjd, hazard::LovCoordinateSystem system)
	{
		hazard::LovCoordinateChart chart;
		chart.valid = true;
		chart.nonGrav = result.nonGrav;
		chart.epochTdb = time::jdFromMjd(mjd);
		chart.coordinateSystem = system;
		chart.nominalCoordinates = values;
		const auto physical = hazard::physicalParametersFromChart(chart, values);
		const std::optional<Eigen::MatrixXd> jacobian =
		    system == hazard::LovCoordinateSystem::Keplerian
		        ? std::optional<Eigen::MatrixXd>{uncertainty::keplerianToPhysicalJacobian(values)}
		        : hazard::physicalJacobianFromChart(chart, values);
		if (!physical || !jacobian)
			throw std::invalid_argument("Invalid elements or singular coordinate conversion");
		values = *physical;
		result.covariance = (*jacobian * result.covariance * jacobian->transpose()).eval();
		result.covariance = (0.5 * (result.covariance + result.covariance.transpose())).eval();
	}

	void restoreOrbit(OrbitSolution& result, const Eigen::VectorXd& values, double mjd)
	{
		auto orbit =
		    make_orbit_from_states_vectors(StateVectors(Vec3D(values(0), values(1), values(2)),
		                                                Vec3D(values(3), values(4), values(5)) / Constants::GAUSS_K),
		                                   time::jdFromMjd(mjd));
		if (!orbit)
			throw std::invalid_argument("Invalid Cartesian state in solution");
		orbit->setEpochMjd(mjd);
		result.nominal = *orbit;
		validateCovariance(result.covariance);
	}
}  // namespace orbital_core::orbit_reader

namespace orbital_core {
	OrbitSolution loadOrbitSolution(const std::filesystem::path& path)
	{
		auto file = path;
		if (std::filesystem::is_directory(path)) {
			const auto [preferred, fallback] = orbitFileCandidates(readableFiles.cartesian, oefFiles.cartesian);
			file = path / (std::filesystem::is_regular_file(path / preferred) ? preferred : fallback);
		}
		std::ifstream stream(file);
		if (!stream)
			throw std::runtime_error("Cannot read solution file: " + file.string());
		stream.imbue(std::locale::classic());
		std::string tag;
		if (!(stream >> tag))
			throw std::invalid_argument("Missing solution header");
		stream.seekg(0);
		return tag == "Format:" ? orbit_reader::readReadable(stream) : orbit_reader::readOef(stream);
	}
}  // namespace orbital_core
