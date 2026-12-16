#include "InitialOrbitFile.h"

#include "orbital_core/Constants.h"
#include "orbital_core/IEphemerisSource.h"
#include "orbital_core/TimeScale.h"
#include "orbital_core/Types.h"

#include <QFile>
#include <QFileInfo>
#include <QDir>
#include <QDebug>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QJsonParseError>

#include <cmath>
#include <stdexcept>

namespace {
	QString requiredString(const QJsonObject& object, const char* key)
	{
		const auto value = object.value(QLatin1String(key));
		if (!value.isString() || value.toString().isEmpty())
			throw std::invalid_argument(std::string("Missing or invalid ") + key);
		return value.toString();
	}

	Vec3D vector(const QJsonObject& object, const char* key)
	{
		const auto value = object.value(QLatin1String(key));
		if (!value.isArray() || value.toArray().size() != 3)
			throw std::invalid_argument(std::string(key) + " must contain three numbers");
		const auto values = value.toArray();
		for (const auto& component : values)
			if (!component.isDouble() || !std::isfinite(component.toDouble()))
				throw std::invalid_argument(std::string(key) + " must contain finite numbers");
		return {values[0].toDouble(), values[1].toDouble(), values[2].toDouble()};
	}
}  // namespace

Orbit_p readInitialOrbitFile(const QString& path)
{
	QFile file(path);
	if (!file.open(QIODevice::ReadOnly))
		throw std::runtime_error("Cannot read initial-orbit file");
	if (file.size() > 1024 * 1024)
		throw std::invalid_argument("Initial-orbit file is too large");
	QJsonParseError error;
	const auto document = QJsonDocument::fromJson(file.readAll(), &error);
	if (error.error != QJsonParseError::NoError || !document.isObject())
		throw std::invalid_argument("Initial-orbit file must be a JSON object");
	const auto root = document.object();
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
	const auto epochValue = root.value("epoch");
	if (!epochValue.isObject())
		throw std::invalid_argument("epoch must be an object");
	const auto epoch = epochValue.toObject();
	const auto value = epoch.value("value");
	if (!value.isDouble() || !std::isfinite(value.toDouble()))
		throw std::invalid_argument("epoch.value must be a finite number");
	const auto format = requiredString(epoch, "format");
	const auto scale = requiredString(epoch, "scale");
	if ((format != "JD" && format != "MJD") || (scale != "TT" && scale != "TDB" && scale != "UTC"))
		throw std::invalid_argument("Epoch format must be JD or MJD, and scale TT, TDB or UTC");
	const double mjd = format == "JD" ? orbital_core::time::mjdFromJd(value.toDouble()) : value.toDouble();
	const auto timeScale = scale == "TT"    ? orbital_core::time::Scale::TT
	                       : scale == "UTC" ? orbital_core::time::Scale::UTC
	                                        : orbital_core::time::Scale::TDB;
	const double mjdTdb = orbital_core::time::toMjdTdb(mjd, timeScale);
	if (!std::isfinite(mjdTdb) || orbital_core::time::jdFromMjd(mjdTdb) <= 0)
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
	auto orbit = make_orbit_from_states_vectors(state, orbital_core::time::jdFromMjd(mjdTdb));
	if (!orbit)
		throw std::invalid_argument("Cannot construct orbit from initial state");
	orbit->setEpochMjd(mjdTdb);
	return orbit;
}

Orbit_p readInitialOrbitForObservations(const QString& observationsPath)
{
	if (observationsPath.isEmpty())
		return {};
	const QFileInfo observations(observationsPath);
	const QString path = observations.dir().filePath(observations.completeBaseName() + "_init_state.json");
	if (!QFileInfo::exists(path))
		return {};
	try {
		return readInitialOrbitFile(path);
	} catch (const InitialOrbitEphemerisError&) {
		throw;
	} catch (const std::exception& error) {
		qWarning().noquote() << "Ignoring invalid initial state" << path << ":" << error.what();
		return {};
	}
}
