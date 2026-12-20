#pragma once

#include "orbital_core/ObsNode.h"
#include <nlohmann/json.hpp>
#include <cmath>
#include <stdexcept>

namespace orbital_core::obs {

	// Plain RWO columns follow the legacy UT1/UTC convention. Metadata retains
	// the submitted epoch and scale when ADES or API input uses a different one.
	inline double rwoEpochJd(double jd, time::Scale sourceScale)
	{
		const auto target = time::legacyObservationScale(jd);
		if (sourceScale == target)
			return jd;
		const double tt = time::toMjdTt(time::mjdFromJd(jd), sourceScale);
		const double converted = time::jdFromMjd(time::fromMjdTt(tt, target));
		if (!std::isfinite(converted))
			throw std::invalid_argument("RWO epoch time conversion unavailable");
		return converted;
	}

	// Standard fixed columns remain authoritative for other readers. These versioned
	// comments retain input precision and ADES metadata that RWO cannot represent.
	inline nlohmann::json rwoInputMetadata(const ObsNode& obs, std::optional<double> gaiaPhotocenterRadiusKm = {})
	{
		nlohmann::json result{
		    {"v", 1},
		    {"station", obs.obsCode},
		    {"jd", obs.JD},
		    {"splitUtc", {obs.hasSplitUtc, obs.utcMjdDay, obs.utcSecondsOfDay}},
		    {"ra", obs.submittedRaRad()},
		    {"dec", obs.submittedDecRad()},
		    {"astCat", obs.astCat},
		    {"program", obs.adesProgramCode},
		    {"notes", obs.notes},
		    {"note2", std::string(1, obs.note2)},
		    {"magnitude", obs.magString},
		    {"band", obs.magBand},
		    {"rmsMag", obs.rmsMag},
		    {"precision", {obs.hasTimeAccuracy, obs.timeAccuracyDays, obs.raAccuracyArcsec, obs.decAccuracyArcsec}},
		    {"sigma", {obs.hasObserverSigma, obs.rmsRaArcsec, obs.rmsDecArcsec, obs.rmsCorr}},
		    {"rmsTime", {obs.hasRmsTime, obs.rmsTimeSec}},
		    {"uncTime", {obs.hasUncTime, obs.uncTimeSec}}};
		if (obs.timeScale != time::legacyObservationScale(obs.JD))
			result["timeScale"] = static_cast<int>(obs.timeScale);
		if (obs.astrometricConvention == AstrometricConvention::Absolute)
			result["astrometricConvention"] = "absolute";
		if (obs.astrometricConvention == AstrometricConvention::GaiaFpr) {
			result["astrometricConvention"] = "gaia_fpr";
			if (gaiaPhotocenterRadiusKm) {
				if (!std::isfinite(*gaiaPhotocenterRadiusKm) || *gaiaPhotocenterRadiusKm <= 0)
					throw std::invalid_argument("Invalid Gaia photocenter radius");
				result["gaiaPhotocenterRadiusKm"] = *gaiaPhotocenterRadiusKm;
			}
		}
		if (obs.nuclearMagnitude)
			result["nuclearMagnitude"] = *obs.nuclearMagnitude;
		if (obs.rovingObserver)
			result["roving"] = {obs.rovingObserver->longitudeDeg, obs.rovingObserver->latitudeDeg,
			                    obs.rovingObserver->heightMeters};
		return result;
	}

}  // namespace orbital_core::obs
