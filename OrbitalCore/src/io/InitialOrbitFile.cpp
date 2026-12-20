#include "orbital_core/InitialOrbitFile.h"
#include "orbital_core/Constants.h"
#include "orbital_core/IEphemerisSource.h"
#include "orbital_core/TimeScale.h"
#include "logger/Logger.h"

#include <nlohmann/json.hpp>
#include <cmath>
#include <fstream>

namespace orbital_core {
	namespace {
		using Json = nlohmann::json;

		const std::string& requiredString(const Json& object, const char* key)
		{
			const auto value = object.find(key);
			if (value == object.end() || !value->is_string() || value->get_ref<const std::string&>().empty())
				throw std::invalid_argument(std::string("Missing or invalid ") + key);
			return value->get_ref<const std::string&>();
		}

		Vec3D vector(const Json& object, const char* key)
		{
			const auto value = object.find(key);
			if (value == object.end() || !value->is_array() || value->size() != 3)
				throw std::invalid_argument(std::string(key) + " must contain three numbers");
			for (const auto& component : *value)
				if (!component.is_number() || !std::isfinite(component.get<double>()))
					throw std::invalid_argument(std::string(key) + " must contain finite numbers");
			return {value->at(0).get<double>(), value->at(1).get<double>(), value->at(2).get<double>()};
		}
	}  // namespace

	Orbit_p readInitialOrbitFile(const std::filesystem::path& path)
	{
		std::ifstream file(path, std::ios::binary | std::ios::ate);
		if (!file)
			throw std::runtime_error("Cannot read initial-orbit file");
		const auto size = file.tellg();
		if (size < 0 || size > 1024 * 1024)
			throw std::invalid_argument("Invalid initial-orbit file size");
		std::string bytes(static_cast<std::size_t>(size), '\0');
		if (!file.seekg(0).read(bytes.data(), static_cast<std::streamsize>(bytes.size())))
			throw std::runtime_error("Cannot read initial-orbit file");
		const auto root = Json::parse(bytes, nullptr, false);
		if (!root.is_object())
			throw std::invalid_argument("Initial-orbit file must be a JSON object");
		const auto center = requiredString(root, "center");
		const auto positionUnit = requiredString(root, "position_unit");
		const auto velocityUnit = requiredString(root, "velocity_unit");
		if ((center != "Sun" && center != "Earth") || (positionUnit != "AU" && positionUnit != "km") ||
		    (velocityUnit != "AU/day" && velocityUnit != "km/s"))
			throw std::invalid_argument(
			    "Expected center Sun or Earth, position_unit AU or km, velocity_unit AU/day or km/s");
		const auto frame = requiredString(root, "frame");
		if (frame != "ECLM J2000" && frame != "EQUM J2000")
			throw std::invalid_argument("Frame must be ECLM J2000 or EQUM J2000");
		if (!root.contains("epoch") || !root.at("epoch").is_object())
			throw std::invalid_argument("epoch must be an object");
		const auto& epoch = root.at("epoch");
		if (!epoch.contains("value") || !epoch.at("value").is_number())
			throw std::invalid_argument("epoch.value must be a finite number");
		const double value = epoch.at("value").get<double>();
		const auto format = requiredString(epoch, "format");
		const auto scale = requiredString(epoch, "scale");
		if ((format != "JD" && format != "MJD") || (scale != "TT" && scale != "TDB" && scale != "UTC"))
			throw std::invalid_argument("Epoch format must be JD or MJD, and scale TT, TDB or UTC");
		const double mjd = format == "JD" ? time::mjdFromJd(value) : value;
		const auto timeScale = scale == "TT" ? time::Scale::TT : scale == "UTC" ? time::Scale::UTC : time::Scale::TDB;
		const double mjdTdb = time::toMjdTdb(mjd, timeScale);
		if (!std::isfinite(mjdTdb) || time::jdFromMjd(mjdTdb) <= 0)
			throw std::invalid_argument("Invalid epoch");
		Vec3D r = vector(root, "position");
		Vec3D v = vector(root, "velocity");
		if (positionUnit == "km")
			r = r / (Constants::AU_IN_METERS / 1000.0);
		if (velocityUnit == "km/s")
			v = v * (Constants::SECONDS_PER_DAY / (Constants::AU_IN_METERS / 1000.0));
		if (frame == "EQUM J2000") {
			const double c = std::cos(Constants::EARTH_INCL), s = std::sin(Constants::EARTH_INCL);
			const auto ecliptic = [c, s](const Vec3D& x) { return Vec3D(x.x, c * x.y + s * x.z, -s * x.y + c * x.z); };
			r = ecliptic(r);
			v = ecliptic(v);
		}
		if (!std::isfinite(r.x) || !std::isfinite(r.y) || !std::isfinite(r.z) || !std::isfinite(v.x) ||
		    !std::isfinite(v.y) || !std::isfinite(v.z))
			throw std::invalid_argument("Initial state is invalid");
		if (center == "Earth") {
			auto* ephemeris = getDefaultEphemerisSource();
			if (!ephemeris || !ephemeris->isAvailable())
				throw InitialOrbitEphemerisError("Earth ephemeris is unavailable for the initial state");
			try {
				const auto earth = ephemeris->queryMjd(EphemerisPlanet::Earth, mjdTdb);
				if (!std::isfinite(earth.R.x) || !std::isfinite(earth.R.y) || !std::isfinite(earth.R.z) ||
				    !std::isfinite(earth.V.x) || !std::isfinite(earth.V.y) || !std::isfinite(earth.V.z))
					throw std::runtime_error("Earth ephemeris returned a non-finite state");
				r = r + earth.R;
				v = v + earth.V;
			} catch (const std::exception& error) {
				throw InitialOrbitEphemerisError(std::string("Cannot convert Earth-centered initial state: ") +
				                                 error.what());
			}
		}
		const StateVectors state(r, v / Constants::GAUSS_K);
		if (!state.isValid())
			throw std::invalid_argument("Initial state is invalid");
		auto orbit = make_orbit_from_states_vectors(state, time::jdFromMjd(mjdTdb));
		if (!orbit)
			throw std::invalid_argument("Cannot construct orbit from initial state");
		orbit->setEpochMjd(mjdTdb);
		return orbit;
	}

	Orbit_p readInitialOrbitForObservations(const std::filesystem::path& observationsPath)
	{
		if (observationsPath.empty())
			return {};
		auto path = observationsPath;
		path.replace_extension();
		path += "_init_state.json";
		std::error_code error;
		if (!std::filesystem::is_regular_file(path, error))
			return {};
		try {
			return readInitialOrbitFile(path);
		} catch (const InitialOrbitEphemerisError&) {
			throw;
		} catch (const std::exception& error) {
			LOG_WARN << "Ignoring invalid initial state " << path << ": " << error.what();
			return {};
		}
	}
}  // namespace orbital_core
