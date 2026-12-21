#pragma once

#include "orbital_core/OrbitSolution.h"
#include "orbital_core/OrbitProjections.h"
#include "orbital_core/hazard/LovCoordinateSystem.h"
#include <iosfwd>
#include <string>
#include <vector>

namespace orbital_core::orbit_reader {
	using Rows = std::vector<std::vector<std::string>>;

	Rows readRows(std::istream& stream, void (*prepareLine)(std::string&) = nullptr);
	double number(std::string token);
	bool contains(const Rows& rows, const std::string& tag);
	const std::vector<std::string>& required(const Rows& rows, const std::string& tag, std::size_t size = 0);
	void validateCovariance(const FitParameterCovariance& covariance);
	void toCartesian(OrbitSolution& result, Eigen::VectorXd& values, double mjd, hazard::LovCoordinateSystem system);
	void restoreOrbit(OrbitSolution& result, const Eigen::VectorXd& values, double mjd);

	OrbitSolution readOef(std::istream& stream);
	OrbitSolution readReadable(std::istream& stream);
	bool matchesReadableSolution(const std::filesystem::path& directory, const std::string& objectName,
	                             const FitResult& fit, const OrbitProjections& projections);
}  // namespace orbital_core::orbit_reader
