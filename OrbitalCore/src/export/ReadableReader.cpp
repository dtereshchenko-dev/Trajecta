#include "OrbitReaderInternal.h"
#include "ReadableLayout.h"
#include "orbital_core/Constants.h"
#include "orbital_core/TimeScale.h"
#include <algorithm>
#include <fstream>
#include <stdexcept>

namespace orbital_core::orbit_reader {
	namespace {
		std::optional<CometPhotometry> readCometPhotometry(const Rows& rows)
		{
			std::optional<CometPhotometry> comet;
			for (const auto& row : rows) {
				if (row.size() < 2 || row[0] != "Comet" || row[1] != "photometry:")
					continue;
				if (comet || row.size() != 6 || row[4] != "phase")
					throw std::invalid_argument("Invalid comet photometry");
				const auto field = [](const std::string& token, const std::string& prefix, bool semicolon) {
					if (!token.starts_with(prefix) || (semicolon && !token.ends_with(';')))
						throw std::invalid_argument("Invalid comet photometry parameter");
					const auto count = token.size() - prefix.size() - (semicolon ? 1 : 0);
					return number(token.substr(prefix.size(), count));
				};
				comet.emplace();
				comet->k1 = field(row[2], "K1=", true);
				comet->k2 = field(row[3], "K2=", true);
				comet->nuclearPhaseCoefficient = field(row[5], "coefficient=", false);
			}
			for (const auto& row : rows) {
				std::optional<double>* value = nullptr;
				std::size_t valueIndex = 0;
				if (row[0] == "M1:" || row[0] == "M2:") {
					if (!comet)
						throw std::invalid_argument("Comet magnitude without matching photometry");
					value = row[0] == "M1:" ? &comet->totalAbsoluteMagnitude : &comet->nuclearAbsoluteMagnitude;
					valueIndex = 1;
				} else if (row.size() >= 3 && (row[0] == "M1" || row[0] == "M2") && row[1] == "sigma") {
					if (!comet || (row[2] != "(photometric):" && row[2] != "(orbit):"))
						throw std::invalid_argument("Invalid comet magnitude uncertainty");
					if (row[0] == "M1")
						value = row[2] == "(photometric):" ? &comet->totalPhotometricSigma : &comet->totalOrbitSigma;
					else
						value =
						    row[2] == "(photometric):" ? &comet->nuclearPhotometricSigma : &comet->nuclearOrbitSigma;
					valueIndex = 3;
				}
				if (value) {
					if (row.size() != valueIndex + 2 || row.back() != "mag" || value->has_value())
						throw std::invalid_argument("Invalid comet magnitude field");
					*value = number(row[valueIndex]);
					if (valueIndex == 3 && **value < 0.0)
						throw std::invalid_argument("Invalid comet magnitude uncertainty");
				}
			}
			return comet;
		}

		NonGravModel readNonGrav(const Rows& rows)
		{
			NonGravModel model;
			if (!contains(rows, "Non-gravitational")) {
				for (const auto& field : readable::ngFields)
					if (contains(rows, std::string(field.name) + ":"))
						throw std::invalid_argument("Missing non-gravitational model");

				return model;
			}
			const auto& description = required(rows, "Non-gravitational");
			if (description.size() < 5 || description[1] != "model:")
				throw std::invalid_argument("Invalid readable non-gravitational model");
			NgModel ng;
			std::size_t tail = 3;
			if (description[2] == "Marsden" && description.size() > 3 && description[3] == "H2O;") {
				ng = NgModel::MarsdenH2O;
				tail = 4;
			} else if (description[2] == "Marsden" && description.size() > 3 && description[3] == "CO;") {
				ng = NgModel::MarsdenCO;
				tail = 4;
			} else if (description[2] == "inverse-square;")
				ng = NgModel::InverseSquare;
			else if (description[2] == "Yarkovsky;")
				ng = NgModel::Yarkovsky;
			else
				throw std::invalid_argument("Unsupported readable non-gravitational model");
			NgParameterMask mask = NgParameterMask::None;

			if (description.size() < tail + 2 || description[tail] != "fitted:")
				throw std::invalid_argument("Invalid readable fitted parameters");
			if (description[tail + 1] != "none" || description.size() != tail + 2) {
				for (std::size_t i = tail + 1; i < description.size(); ++i) {
					std::string_view name = description[i];
					if (name.ends_with(',') != (i + 1 < description.size()))
						throw std::invalid_argument("Invalid readable fitted parameters");
					if (name.ends_with(','))
						name.remove_suffix(1);
					const auto field = std::ranges::find(readable::ngFields, name, &readable::NgField::name);
					if (field == readable::ngFields.end() || hasNgParameter(mask, field->mask))
						throw std::invalid_argument("Invalid readable fitted parameter");
					mask = mask | field->mask;
				}
			}
			model.setModel(ng);
			model.setEnabled(true);
			model.setFitParameterMask(mask);
			if (model.fitParameterMask() != mask)
				throw std::invalid_argument("Invalid readable fitted parameter mask");
			const auto parameter = [&](NgParameter id) {
				const auto& field = readable::ngFields.at(static_cast<std::size_t>(id));
				const auto& row = required(rows, std::string(field.name) + ":");
				if (row.size() < 3 || row[2] != field.unit)
					throw std::invalid_argument("Invalid readable non-gravitational parameter");
				return number(row[1]);
			};
			model.setParams(parameter(NgParameter::A1), parameter(NgParameter::A2), parameter(NgParameter::A3));
			model.setDT(parameter(NgParameter::DT));

			return model;
		}
	}  // namespace

	struct ReadableParameters {
		std::string objectName, type;
		double mjd;
		NonGravModel nonGrav;
		std::vector<std::string> names;
		Eigen::VectorXd values;
	};

	static ReadableParameters readParameters(const Rows& rows)
	{
		if (required(rows, "Format:", 2)[1] != readableOrbitFormatVersion)
			throw std::invalid_argument("Unsupported readable orbit format version");
		if (rows.size() < 2)
			throw std::invalid_argument("Missing readable orbit title");
		const auto& title = rows[1];
		if (title.size() < 4 || title[title.size() - 3] != "-" || title.back() != "orbit")
			throw std::invalid_argument("Invalid readable orbit title");
		ReadableParameters result;
		result.type = title[title.size() - 2];
		for (std::size_t i = 0; i + 3 < title.size(); ++i) {
			if (!result.objectName.empty())
				result.objectName += ' ';
			result.objectName += title[i];
		}
		const auto& epoch = required(rows, "Epoch:");
		if (epoch.size() != 4 || epoch[1] != "MJD" || epoch[3] != "TDB")
			throw std::invalid_argument("Expected readable epoch in MJD TDB");
		result.mjd = number(epoch[2]);
		if (!(time::jdFromMjd(result.mjd) > 0))
			throw std::invalid_argument("Invalid solution epoch");
		const auto& center = required(rows, "Center:");
		if (center != std::vector<std::string>{"Center:", "Sun;", "frame:", "ECLM", "J2000"})
			throw std::invalid_argument("Unsupported readable center or frame");
		result.nonGrav = readNonGrav(rows);
		auto layout = readable::layout(result.type, result.nonGrav);
		result.names = std::move(layout.names);
		const auto parameterHeader = std::ranges::find_if(
		    rows, [](const auto& row) { return row.size() >= 3 && row[0] == "Parameter" && row[1] == "Value"; });
		const int n = static_cast<int>(result.names.size());
		if (parameterHeader == rows.end() || std::distance(parameterHeader, rows.end()) <= n)
			throw std::invalid_argument("Missing readable orbit parameters");
		result.values.resize(n);
		for (int i = 0; i < n; ++i) {
			const auto& row = *(parameterHeader + 1 + i);
			if (row.size() != 4 || row[0] != result.names[i] || row[3] != layout.units[i])
				throw std::invalid_argument("Invalid readable orbit parameter order");
			result.values(i) = number(row[1]);
			if (i >= 6 && result.values(i) != result.nonGrav.fitParameterValue(i - 6))
				throw std::invalid_argument("Readable non-gravitational values disagree");
		}
		return result;
	}

	static FitParameterCovariance readCovariance(const Rows& rows, const std::vector<std::string>& names)
	{
		const int n = static_cast<int>(names.size());
		const auto matrix = std::ranges::find_if(rows, [](const auto& row) {
			return row.size() == 3 && row[0] == "Objective-scaled" && row[1] == "covariance" && row[2] == "matrix:";
		});
		if (matrix == rows.end())
			return {};
		if (std::distance(matrix, rows.end()) < n + 2 || *(matrix + 1) != names)
			throw std::invalid_argument("Missing or invalid readable covariance");
		FitParameterCovariance covariance(n, n);
		for (int i = 0; i < n; ++i) {
			const auto& row = *(matrix + 2 + i);
			if (row.size() != static_cast<std::size_t>(n + 1) || row[0] != names[i])
				throw std::invalid_argument("Invalid readable covariance row");
			for (int j = 0; j < n; ++j)
				covariance(i, j) = number(row[j + 1]);
		}
		return covariance;
	}

	bool matchesReadableSolution(const std::filesystem::path& directory, const std::string& objectName,
	                             const FitResult& fit, const OrbitProjections& projections)
	{
		if (!fit.fitEpochOrbit || !fit.orbit)
			return false;
		const auto matches = [&](const char* filename, std::string_view type, const OrbitProjection& expected) {
			const auto path = directory / filename;
			if (!std::filesystem::exists(path))
				return type != "cartesian";
			if (!expected.available())
				return false;
			std::ifstream input(path);
			const auto rows = readRows(input);
			const auto saved = readParameters(rows);
			if (saved.type != type || saved.objectName != objectName || saved.mjd != expected.epochMjdTdb ||
			    !projections.matchesModel(saved.nonGrav) || saved.values.size() != expected.values.size() ||
			    saved.values != expected.values)
				return false;
			const auto covariance = readCovariance(rows, saved.names);
			const auto& header = required(rows, "Covariance:");
			if (!expected.hasCovariance())
				return !covariance.size() && header.size() == 2 && header[1] == "unavailable";
			return covariance.size() && covariance == expected.covariance && header.size() == 6 &&
			       header[1] == "objective-scaled;" &&
			       number(header.back()) == fit.uncertainty.covarianceObjectiveScale;
		};
		if (!matches(readableFiles.cartesian, "cartesian", projections.cartesian))
			return false;
		if (projections.cometary)
			return !std::filesystem::exists(directory / readableFiles.keplerian) &&
			       !std::filesystem::exists(directory / readableFiles.equinoctial) &&
			       matches(readableFiles.cometary, "cometary", projections.classical);
		return !std::filesystem::exists(directory / readableFiles.cometary) &&
		       matches(readableFiles.keplerian, "keplerian", projections.classical) &&
		       matches(readableFiles.equinoctial, "equinoctial", projections.equinoctial);
	}

	OrbitSolution readReadable(std::istream& stream)
	{
		const auto rows = readRows(stream);
		auto [objectName, type, mjd, nonGrav, names, values] = readParameters(rows);
		OrbitSolution result;
		result.objectName = std::move(objectName);
		result.nonGrav = nonGrav;
		result.covariance = readCovariance(rows, names);
		if (!result.covariance.size())
			throw std::invalid_argument("Missing readable covariance");
		validateCovariance(result.covariance);
		if (type != "cartesian") {
			const int first = type == "equinoctial" ? 5 : 2;
			for (int i = first; i < 6; ++i) {
				values(i) *= Constants::DEG_TO_RAD;
				result.covariance.row(i) *= Constants::DEG_TO_RAD;
				result.covariance.col(i) *= Constants::DEG_TO_RAD;
			}
			toCartesian(result, values, mjd,
			            type == "equinoctial" ? hazard::LovCoordinateSystem::Equinoctial
			            : type == "keplerian" ? hazard::LovCoordinateSystem::Keplerian
			                                  : hazard::LovCoordinateSystem::Cometary);
		}
		restoreOrbit(result, values, mjd);
		for (const auto& row : rows) {
			if (row.size() >= 4 && row[0] == "Absolute" && row[1] == "magnitude" && row[2] == "H:")
				result.absoluteMagnitude = number(row[3]);
			if (row.size() >= 4 && row[0] == "Photometric" && row[1] == "slope" && row[2] == "G:")
				result.slopeG = number(row[3]);
		}
		result.cometPhotometry = readCometPhotometry(rows);
		return result;
	}
}  // namespace orbital_core::orbit_reader
