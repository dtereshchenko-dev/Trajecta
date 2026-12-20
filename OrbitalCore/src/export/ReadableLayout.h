#pragma once

#include "orbital_core/OrbitFileFormat.h"
#include "orbital_core/nongrav/NonGravModel.h"
#include <array>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace orbital_core::readable {
	struct NgField {
		const char* name;
		const char* unit;
		NgParameterMask mask;
	};

	// Indexed by NgParameter. Unlike OEF, all coefficients are in physical units.
	inline constexpr std::array<NgField, NonGravModel::maxFitParams> ngFields{{
	    {"A1", "AU/day^2", NgParameterMask::A1},
	    {"A2", "AU/day^2", NgParameterMask::A2},
	    {"A3", "AU/day^2", NgParameterMask::A3},
	    {"DT", "days", NgParameterMask::DT},
	}};

	struct Layout {
		const char* filename;
		std::vector<std::string> names;
		std::vector<std::string> units;
	};

	[[nodiscard]] inline Layout layout(std::string_view type, const NonGravModel& ng)
	{
		Layout out;
		if (type == "cartesian")
			out = {readableFiles.cartesian,
			       {"x", "y", "z", "vx", "vy", "vz"},
			       {"AU", "AU", "AU", "AU/day", "AU/day", "AU/day"}};
		else if (type == "equinoctial")
			out = {readableFiles.equinoctial, {"a", "h", "k", "p", "q", "lambda"}, {"AU", "1", "1", "1", "1", "deg"}};
		else if (type == "keplerian")
			out = {readableFiles.keplerian,
			       {"a", "e", "i", "Omega", "omega", "M"},
			       {"AU", "1", "deg", "deg", "deg", "deg"}};
		else if (type == "cometary")
			out = {readableFiles.cometary,
			       {"q", "e", "i", "Omega", "omega", "true_anomaly"},
			       {"AU", "1", "deg", "deg", "deg", "deg"}};
		else
			throw std::invalid_argument("Unsupported readable orbit representation");
		for (int i = 0; i < ng.numFitParams(); ++i) {
			const auto& field = ngFields.at(static_cast<std::size_t>(ng.fitParameterAt(i)));
			out.names.emplace_back(field.name);
			out.units.emplace_back(field.unit);
		}
		return out;
	}
}  // namespace orbital_core::readable
