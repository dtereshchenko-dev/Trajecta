#pragma once

#include <array>

namespace orbital_core {
	enum class OrbitFileFormat { Readable, Oef };

	inline constexpr OrbitFileFormat activeOrbitFileFormat = OrbitFileFormat::Readable;
	inline constexpr const char* readableOrbitFormatVersion = "v1.0";

	inline constexpr auto fitSummaryFile = "fit_summary.txt";
	inline constexpr auto covarianceFile = "covariance.txt";
	inline constexpr auto planetocentricFile = "orbit_planetocentric.txt";

	struct OrbitFileNames {
		const char* cartesian;
		const char* equinoctial;
		const char* keplerian;
		const char* cometary;
		const char* residuals;

		[[nodiscard]] constexpr auto automatic() const
		{
			return std::array{cartesian, equinoctial, keplerian, cometary, residuals, fitSummaryFile};
		}
	};

	inline constexpr OrbitFileNames readableFiles{"orbit_cartesian.txt", "orbit_equinoctial.txt", "orbit_keplerian.txt",
	                                              "orbit_cometary.txt", "residuals.txt"};
	inline constexpr OrbitFileNames oefFiles{"orbit_cartesian_oef.txt", "orbit_equinoctial_oef.txt",
	                                         "orbit_keplerian_oef.txt", "orbit_cometary_oef.txt",
	                                         "weighted_residuals_rwo.txt"};

	[[nodiscard]] constexpr const OrbitFileNames& orbitFiles(OrbitFileFormat format)
	{
		return format == OrbitFileFormat::Readable ? readableFiles : oefFiles;
	}

	[[nodiscard]] constexpr auto orbitFileCandidates(const char* readable, const char* oef)
	{
		return activeOrbitFileFormat == OrbitFileFormat::Readable ? std::array{readable, oef}
		                                                          : std::array{oef, readable};
	}
}  // namespace orbital_core
