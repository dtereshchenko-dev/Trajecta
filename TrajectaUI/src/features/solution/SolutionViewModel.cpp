#include "SolutionViewModel.h"
#include "util/CalculationTime.h"

#include <orbital_core/Exporter.h>
#include <orbital_core/TimeScale.h>
#include <orbital_core/hazard/ImpactEnergy.h>
#include <orbital_core/hazard/PhaClassifier.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <ranges>
#include <utility>
#include <QSet>
#include "util/FormatUtils.h"

namespace {
	QString epochText(double jd) { return QString::number(jd, 'f', 9) + QStringLiteral(" JD TDB"); }

	QVariantMap elementRow(QString label, QString unit, orbital_core::OrbitQuantity item)
	{
		return {{"label", label}, {"unit", unit}, {"value", item.value}, {"sigma", item.sigma}};
	}

	QVariantList equinoctialRows(const orbital_core::OrbitView& view)
	{
		const auto& equ = view.heliocentric->equinoctial;
		if (view.relative ? !view.relative->equinoctial : !equ.available())
			return {};
		const QStringList labels{"a", "h", "k", "p", "q", QString::fromUtf8("\xce\xbb")};
		QVariantList rows;
		for (int i = 0; i < 6; ++i) {
			const auto item = view.relative ? (*view.relative->equinoctial)[i]
			                                : orbital_core::OrbitQuantity{equ.values(i), equ.sigmas(i)};
			const QString unit = i == 0 ? (view.relative ? "km" : "AU") : i == 5 ? "\xc2\xb0" : "";
			rows.append(elementRow(labels[i], unit, item));
		}
		return rows;
	}

	QVariantMap relativeData(const orbital_core::PlanetocentricOrbit& orbit)
	{
		const bool peri = orbit.usePeriapsis();
		const QString deg = QChar(0xb0);
		QVariantList elements{elementRow(peri ? "q" : "a", "km", peri ? orbit.q : orbit.a),
		                      elementRow("e", {}, orbit.e),
		                      elementRow("i", deg, orbit.inclination),
		                      elementRow(QChar(0x3a9), deg, orbit.node),
		                      elementRow(QChar(0x3c9), deg, orbit.periapsis),
		                      elementRow(peri ? QString(QChar(0x3bd)) : QStringLiteral("M"), deg,
		                                 peri ? orbit.trueAnomaly : orbit.meanAnomaly)};
		QVariantList state, sigmas;
		if (orbit.fitState)
			for (const auto& item : orbit.fitState->components) {
				state.append(item.value);
				sigmas.append(item.sigma);
			}
		const QVariantList derived{elementRow("q", "km", orbit.q),
		                           elementRow("Q", "km", orbit.apocenter),
		                           elementRow("1/a", "1/km", orbit.inverseA),
		                           elementRow(SolutionViewModel::tr("Period"), "days", orbit.period),
		                           elementRow("n", "deg/day", orbit.meanMotion),
		                           elementRow(SolutionViewModel::tr("True anomaly"), "deg", orbit.trueAnomaly)};
		return {{"origin", QString::fromLatin1(orbit.origin().data())},
		        {"dynamics", FormatUtils::relativeDynamics(orbit.dynamics)},
		        {"elements", elements},
		        {"derived", derived},
		        {"state", state},
		        {"stateSigmas", sigmas},
		        {"period", orbit.period.value},
		        {"sigmaPeriod", orbit.period.sigma}};
	}

	QString formatDiameter(double km, bool meters)
	{
		const double value = meters ? km * 1000.0 : km;
		const int digits = meters           ? (value >= 1.0 ? 0 : 2)
		                   : value >= 100.0 ? 0
		                   : value >= 10.0  ? 1
		                   : value >= 1.0   ? 2
		                                    : 3;
		return QString::number(value, 'f', digits);
	}

	QVariantMap sizeRow(double absoluteMagnitude, double albedoLo, double albedoHi)
	{
		const double smallKm = orbital_core::hazard::diameterFromMagnitudeKm(absoluteMagnitude, albedoHi);
		const double largeKm = orbital_core::hazard::diameterFromMagnitudeKm(absoluteMagnitude, albedoLo);
		const bool meters = largeKm < 1.0;
		return {{"label", QString::number(albedoLo, 'f', 2) + QChar(0x2013) + QString::number(albedoHi, 'f', 2)},
		        {"value", formatDiameter(smallKm, meters) + QChar(0x2013) + formatDiameter(largeKm, meters)},
		        {"unit", meters ? QStringLiteral("m") : QStringLiteral("km")},
		        {"albedoLo", albedoLo},
		        {"albedoHi", albedoHi},
		        {"diameterLoKm", smallKm},
		        {"diameterHiKm", largeKm}};
	}
}  // namespace

SolutionViewModel::SolutionViewModel(QObject* parent) : QObject(parent) {}

QString SolutionViewModel::initialStateSource() const
{
	if (!m_snapshot || !m_snapshot->initial.orbit || m_snapshot->initial.method.empty())
		return {};
	return m_snapshot->initial.supplied ? QStringLiteral("file") : QStringLiteral("automatic");
}

QVariantMap SolutionViewModel::nominalEarthEntry() const
{
	if (!m_snapshot || !m_snapshot->nominalEarthEntry)
		return {};
	const auto& entry = *m_snapshot->nominalEarthEntry;
	const auto& crossing = entry.crossing;
	const double utc = orbital_core::time::fromMjdTdb(crossing.mjdTdb, orbital_core::time::Scale::UTC);
	const auto coordinate = [](double value, const char* positive, const char* negative) {
		return QString::number(std::abs(value), 'f', 5) + QString::fromUtf8("° ") +
		       QString::fromLatin1(value < 0 ? negative : positive);
	};
	return {{"utc", CalculationTime::formatUtc(utc)},
	        {"latitude", coordinate(crossing.latitudeDeg, "N", "S")},
	        {"longitude", coordinate(crossing.longitudeDeg, "E", "W")},
	        {"altitudeKm", entry.altitudeKm}};
}

QString SolutionViewModel::nominalEarthEntryError() const
{
	return m_snapshot ? QString::fromStdString(m_snapshot->nominalEarthEntryError) : QString();
}

bool SolutionViewModel::publish(const orbital_core::FitPipelineResult& result, const QString& directory,
                                const orbital_core::hazard::PlanetMoidTable& moids,
                                const std::optional<orbital_core::OrbitView>& view)
{
	if (result.fit.cancelled || !result.fit.orbit)
		return false;
	auto prepared = view && view->heliocentric && view->heliocentric->matches(result.fit)
	                    ? *view
	                    : orbital_core::makeOrbitView(result, view ? view->requested : orbital_core::OrbitCenter{});
	m_snapshot = result;
	m_photometry = orbital_core::photometry::fit(orbital_core::photometry::observations(result.fit).data(),
	                                             result.effectiveConfig.photometry.asteroidG);
	m_cometPhotometry = orbital_core::photometry::fitComet(orbital_core::photometry::observations(result.fit).data(),
	                                                       result.effectiveConfig.photometry);
	m_moids = moids;
	m_directory = directory;
	m_view = std::move(prepared);
	m_orbit.setFromFit(result, *m_view.heliocentric);
	m_observations.setResult(result);
	m_covariance.setResult(result.fit, m_view.heliocentric);
	m_scene.setOrbit(result.fit.orbit);
	m_scene.setRelativeSolution(result);
	const auto observations = result.fittedObservations();
	m_arcDays = 0;
	if (observations.size() > 1) {
		const auto [lo, hi] = std::ranges::minmax_element(observations, {}, &ObsNode::JD);
		m_arcDays = (*hi).JD - (*lo).JD;
	}
	m_diagnostics.setFromResult(result, m_arcDays);
	refreshView();
	emit changed();
	return true;
}

QStringList SolutionViewModel::orbitCenters() const
{
	QStringList items{tr("Auto")};
	for (auto body : orbital_core::orbitCenters)
		items.append(QString::fromLatin1(orbital_core::orbitCenterName(body).data()));
	return items;
}

int SolutionViewModel::centerIndex() const
{
	if (!m_view.requested)
		return 0;
	const auto& bodies = orbital_core::orbitCenters;
	return 1 + static_cast<int>(std::ranges::find(bodies, *m_view.requested) - bodies.begin());
}

QString SolutionViewModel::centerName() const
{
	return QString::fromLatin1(orbital_core::orbitCenterName(m_view.center()).data());
}

QStringList SolutionViewModel::orbitLabels() const
{
	if (!m_view.relative)
		return m_orbit.orbitalClasses();
	const auto e = m_view.relative->e.value;
	return {centerName(), e < 1 ? tr("Elliptic") : e > 1 ? tr("Hyperbolic") : tr("Parabolic")};
}

void SolutionViewModel::refreshView()
{
	m_relativeOrbit = m_view.relative ? relativeData(*m_view.relative) : QVariantMap{};
	m_scene.relative()->suggestCenter(m_view.center());
	m_equinoctialElements = equinoctialRows(m_view);
	emit centerChanged();
}

void SolutionViewModel::openRelativeMotion()
{
	if (!m_view.relative || !converged() || m_scene.relative()->relativeBusy())
		return;
	m_scene.relative()->openCenter(m_view.center());
	m_scene.setRelativeMode(true);
	emit relativeMotionRequested();
}

void SolutionViewModel::selectCenter(int index)
{
	if (!m_snapshot || index == centerIndex() || index < 0 ||
	    index > static_cast<int>(orbital_core::orbitCenters.size()))
		return;
	try {
		orbital_core::OrbitCenter requested;
		if (index)
			requested = orbital_core::orbitCenters[index - 1];
		const bool wasRelative = m_view.relative.has_value();
		m_view = m_view.withCenter(*m_snapshot, requested);
		refreshView();
		if (converged() && !m_directory.isEmpty() && (wasRelative || m_view.relative)) {
			try {
				orbital_core::Exporter::updateOrbitView(*m_snapshot, m_directory.toStdWString(), m_view);
			} catch (const std::exception& ex) {
				emit centerError(
				    tr("Orbit displayed, but the report was not updated: %1").arg(QString::fromUtf8(ex.what())));
			}
		}
	} catch (const std::exception& ex) {
		emit centerChanged();
		emit centerError(QString::fromUtf8(ex.what()));
	}
}

QString SolutionViewModel::designation() const
{
	return m_snapshot ? QString::fromStdString(m_snapshot->observations.objectName) : QString();
}

QString SolutionViewModel::objectTitle() const
{
	if (!m_snapshot)
		return {};
	auto name = QString::fromStdString(Helpers::unpackMpcPackedDesignation(m_snapshot->observations.objectName));
	if (name != designation())
		name.insert(4, ' ');
	return name;
}

QString SolutionViewModel::epoch() const
{
	return m_snapshot ? epochText(m_snapshot->fit.orbit->getEpoch()) : QString();
}

QString SolutionViewModel::status() const
{
	if (!m_snapshot)
		return tr("No solution");
	if (m_snapshot->fit.converged)
		return tr("Converged");
	using Status = orbital_core::FitSelectionStatus;
	switch (m_snapshot->fit.selectionStatus) {
		case Status::PassLimit:
			return tr("Observation selection limit reached");
		case Status::InsufficientObservations:
			return tr("Too few observations after rejection");
		case Status::SafeguardRollback:
			return tr("Observation selection safeguard reached");
		default:
			return tr("Fit not converged");
	}
}

int SolutionViewModel::total() const { return m_snapshot ? static_cast<int>(m_snapshot->observations.all.size()) : 0; }

int SolutionViewModel::included() const
{
	return m_snapshot ? static_cast<int>(m_snapshot->fit.keptObsIndices.size()) : 0;
}

double SolutionViewModel::rms() const { return m_snapshot ? m_snapshot->fit.cost : 0; }

double SolutionViewModel::normalizedRms() const
{
	return m_snapshot ? m_snapshot->fit.normalizedRms : std::numeric_limits<double>::quiet_NaN();
}

bool SolutionViewModel::cometary() const { return m_view.heliocentric && m_view.heliocentric->cometary; }

bool SolutionViewModel::hasSigmas() const
{
	return m_snapshot && ((m_view.heliocentric && m_view.heliocentric->classical.hasCovariance()) ||
	                      m_snapshot->fit.uncertainty.hasElementCovariance ||
	                      m_snapshot->fit.uncertainty.cometaryElementCovariance.has_value());
}

double SolutionViewModel::orbitQualityU() const
{
	return m_snapshot ? m_snapshot->fit.uncertainty.orbitQualityU : std::numeric_limits<double>::quiet_NaN();
}

QString SolutionViewModel::epochMjd() const
{
	return m_snapshot ? QString::number(m_snapshot->fit.orbit->epochMjd(), 'f', 9) : QString();
}

QString SolutionViewModel::fitEpochMjd() const
{
	if (!m_snapshot || !m_snapshot->fit.fitEpochOrbit)
		return {};
	return QString::number(m_snapshot->fit.fitEpochOrbit->epochMjd(), 'f', 9);
}

QString SolutionViewModel::fitEpochUtc() const
{
	if (!m_snapshot || !m_snapshot->fit.fitEpochOrbit)
		return {};
	const double utc =
	    orbital_core::time::fromMjdTdb(m_snapshot->fit.fitEpochOrbit->epochMjd(), orbital_core::time::Scale::UTC);
	return CalculationTime::formatUtc(utc);
}

QString SolutionViewModel::calculationStartUtc() const
{
	if (!m_snapshot)
		return {};
	const auto utc = CalculationTime::defaultStartUtc(m_snapshot->fit);
	if (!utc)
		return {};
	return CalculationTime::formatUtc(*utc);
}

QString SolutionViewModel::arcRange() const
{
	if (!m_snapshot || !included())
		return {};
	const auto observations = m_snapshot->fittedObservations();
	const auto [lo, hi] = std::ranges::minmax_element(observations, {}, &ObsNode::JD);
	return QString::fromStdString(Convertors::convertJDToGregorian((*lo).JD)).left(10) + " / " +
	       QString::fromStdString(Convertors::convertJDToGregorian((*hi).JD)).left(10);
}

int SolutionViewModel::stationCount() const
{
	QSet<QString> stations;
	if (m_snapshot)
		for (const auto& o : m_snapshot->fittedObservations())
			stations.insert(QString::fromStdString(o.obsCode));
	return static_cast<int>(stations.size());
}

QVariantList SolutionViewModel::stateVector() const
{
	if (!m_view.heliocentric || !m_view.heliocentric->cartesian.available())
		return {};
	const auto& x = m_view.heliocentric->cartesian.values;
	return {x(0), x(1), x(2), x(3), x(4), x(5)};
}

QVariantList SolutionViewModel::stateVectorSigmas() const
{
	if (!m_view.heliocentric || !m_view.heliocentric->cartesian.available())
		return {};
	const auto& x = m_view.heliocentric->cartesian.sigmas;
	return {x(0), x(1), x(2), x(3), x(4), x(5)};
}

bool SolutionViewModel::hasGaiaObservations() const
{
	return m_snapshot &&
	       std::ranges::any_of(m_snapshot->observations.all, [](const auto& obs) { return obs.obsCode == "258"; });
}

bool SolutionViewModel::hasGaiaFprObservations() const
{
	return m_snapshot && std::ranges::any_of(m_snapshot->observations.all, [](const auto& obs) {
		       return obs.astrometricConvention == orbital_core::obs::AstrometricConvention::GaiaFpr;
	       });
}

QString SolutionViewModel::gaiaSummary() const
{
	if (!hasGaiaObservations())
		return {};
	const auto& observations = m_snapshot->observations;
	const auto fprCount = std::ranges::count_if(observations.all, [](const auto& obs) {
		return obs.astrometricConvention == orbital_core::obs::AstrometricConvention::GaiaFpr;
	});
	const auto otherCount = std::ranges::count_if(observations.all, [](const auto& obs) {
		return obs.obsCode == "258" && obs.astrometricConvention != orbital_core::obs::AstrometricConvention::GaiaFpr;
	});
	if (!fprCount)
		return tr("Gaia observations: %1").arg(otherCount);
	QString source;
	switch (observations.gaiaRadiusSource) {
		case orbital_core::GaiaRadiusSource::Sbdb:
			source = tr("SBDB");
			break;
		case orbital_core::GaiaRadiusSource::FitEstimate:
			source = tr("fit estimate");
			break;
		case orbital_core::GaiaRadiusSource::None:
			source = tr("no correction");
			break;
		case orbital_core::GaiaRadiusSource::Unknown:
			break;
	}
	const auto radius = observations.gaiaPhotocenterRadiusKm.value_or(0.0);
	const auto summary = source.isEmpty()
	                         ? tr("Gaia FPR: %1 · radius %2 km").arg(fprCount).arg(radius, 0, 'g', 5)
	                         : tr("Gaia FPR: %1 · radius %2 km (%3)").arg(fprCount).arg(radius, 0, 'g', 5).arg(source);
	return otherCount ? tr("Gaia observations: %1 · %2").arg(otherCount).arg(summary) : summary;
}

double SolutionViewModel::absoluteMagnitude() const
{
	if (cometPhotometry())
		return std::numeric_limits<double>::quiet_NaN();
	return m_photometry.absoluteMagnitude.value_or(std::numeric_limits<double>::quiet_NaN());
}

double SolutionViewModel::absoluteMagnitudeSigma() const
{
	if (!m_snapshot || cometPhotometry())
		return std::numeric_limits<double>::quiet_NaN();
	return m_snapshot->fit.uncertainty.absoluteMagnitudeOrbitSigma.value_or(std::numeric_limits<double>::quiet_NaN());
}

double SolutionViewModel::absoluteMagnitudePhotometricSigma() const
{
	if (!m_snapshot || cometPhotometry())
		return std::numeric_limits<double>::quiet_NaN();
	return m_photometry.measurementSigma.value_or(std::numeric_limits<double>::quiet_NaN());
}

bool SolutionViewModel::cometPhotometry() const
{
	if (!m_snapshot)
		return false;
	return m_snapshot->usesCometPhotometry();
}

double SolutionViewModel::cometTotalMagnitude() const
{
	return m_cometPhotometry.total.absoluteMagnitude.value_or(std::numeric_limits<double>::quiet_NaN());
}

double SolutionViewModel::cometNuclearMagnitude() const
{
	return m_cometPhotometry.nuclear.absoluteMagnitude.value_or(std::numeric_limits<double>::quiet_NaN());
}

double SolutionViewModel::cometTotalMagnitudeSigma() const
{
	return m_snapshot && cometPhotometry() ? m_snapshot->fit.uncertainty.cometTotalMagnitudeOrbitSigma.value_or(
	                                             std::numeric_limits<double>::quiet_NaN())
	                                       : std::numeric_limits<double>::quiet_NaN();
}

double SolutionViewModel::cometNuclearMagnitudeSigma() const
{
	return m_snapshot && cometPhotometry() ? m_snapshot->fit.uncertainty.cometNuclearMagnitudeOrbitSigma.value_or(
	                                             std::numeric_limits<double>::quiet_NaN())
	                                       : std::numeric_limits<double>::quiet_NaN();
}

double SolutionViewModel::cometTotalMagnitudePhotometricSigma() const
{
	return m_snapshot && cometPhotometry()
	           ? m_cometPhotometry.total.measurementSigma.value_or(std::numeric_limits<double>::quiet_NaN())
	           : std::numeric_limits<double>::quiet_NaN();
}

double SolutionViewModel::cometNuclearMagnitudePhotometricSigma() const
{
	return m_snapshot && cometPhotometry()
	           ? m_cometPhotometry.nuclear.measurementSigma.value_or(std::numeric_limits<double>::quiet_NaN())
	           : std::numeric_limits<double>::quiet_NaN();
}

QVariantList SolutionViewModel::sizeEstimates() const
{
	const double h = absoluteMagnitude();
	if (!m_snapshot || !std::isfinite(h))
		return {};
	constexpr std::array<std::pair<double, double>, 5> bands{
	    {{0.05, 0.10}, {0.10, 0.15}, {0.15, 0.25}, {0.25, 0.50}, {0.50, 1.00}}};
	QVariantList rows;
	for (const auto& [lo, hi] : bands)
		rows.append(sizeRow(h, lo, hi));
	return rows;
}

QVariantMap SolutionViewModel::typicalSize() const
{
	const double h = absoluteMagnitude();
	return m_snapshot && std::isfinite(h) ? sizeRow(h, 0.05, 0.25) : QVariantMap{};
}

double SolutionViewModel::earthMoidKm() const
{
	return m_moids[orbital_core::hazard::Planet::Earth] * (Constants::AU_IN_METERS / 1000.0);
}

orbital_core::hazard::PhaStatus SolutionViewModel::phaClassification() const
{
	if (!m_snapshot)
		return orbital_core::hazard::PhaStatus::NotApplicable;
	using namespace orbital_core::hazard;
	return classifyPha(!cometPhotometry(), absoluteMagnitude(), m_moids[Planet::Earth]);
}

bool SolutionViewModel::potentiallyHazardous() const
{
	return phaClassification() == orbital_core::hazard::PhaStatus::Pha;
}

QString SolutionViewModel::phaStatus() const
{
	using orbital_core::hazard::PhaStatus;
	switch (phaClassification()) {
		case PhaStatus::Pha:
			return tr("PHA");
		case PhaStatus::NotPha:
			return tr("Not PHA");
		case PhaStatus::Unknown:
			return tr("Unknown");
		case PhaStatus::NotApplicable:
			return {};
	}
	return {};
}

QVariantList SolutionViewModel::planetMoids() const
{
	QVariantList rows;
	for (const auto planet : orbital_core::hazard::kAllPlanets) {
		if (planet == orbital_core::hazard::Planet::Moon)
			continue;
		const auto label = orbital_core::hazard::longLabel(planet);
		const double au = m_moids[planet];
		rows.append(QVariantMap{{"planet", QString::fromUtf8(label.data(), label.size())},
		                        {"au", au},
		                        {"km", au * (Constants::AU_IN_METERS / 1000.0)}});
	}
	return rows;
}

bool SolutionViewModel::nonGravEnabled() const { return m_snapshot && m_snapshot->fit.finalNonGrav.enabled(); }

QString SolutionViewModel::nonGravModel() const
{
	if (!m_snapshot)
		return {};
	if (!nonGravEnabled())
		return tr("Off");
	switch (m_snapshot->fit.finalNonGrav.model()) {
		case NgModel::MarsdenH2O:
			return tr("Marsden H2O");
		case NgModel::MarsdenCO:
			return tr("Marsden CO");
		case NgModel::InverseSquare:
			return tr("Inverse-square");
		case NgModel::Yarkovsky:
			return tr("Yarkovsky");
			return tr("Inverse-square");
		case NgModel::None:
			return tr("Off");
	}
	return tr("Unknown");
}

QVariantList SolutionViewModel::nonGravParameters() const
{
	if (!m_snapshot)
		return {};
	const auto& result = m_snapshot->fit;
	const auto& model = result.finalNonGrav;
	const auto supported =
	    model.enabled() ? NonGravModel::defaultFitParameterMaskFor(model.model()) : NgParameterMask::None;
	const double missing = std::numeric_limits<double>::quiet_NaN();
	const std::array values{model.A1(), model.A2(), model.A3(), model.DT()};
	std::array sigmas{missing, missing, missing, missing};
	if (m_view.heliocentric && m_view.heliocentric->cartesian.hasCovariance())
		for (int i = 0; i < model.numFitParams(); ++i)
			sigmas[static_cast<int>(model.fitParameterAt(i))] = m_view.heliocentric->cartesian.sigmas(6 + i);
	const QStringList labels{"A1", "A2", "A3", "DT"};
	QVariantList rows;
	for (int i = 0; i < NonGravModel::maxFitParams; ++i) {
		const auto bit = static_cast<NgParameterMask>(1u << i);
		const bool estimated = hasNgParameter(model.fitParameterMask(), bit);
		const bool used = model.enabled() && (hasNgParameter(supported, bit) || estimated ||
		                                      (values[i] != 0.0 && (i < 3 || model.model() == NgModel::InverseSquare)));
		rows.append(QVariantMap{{"label", labels[i]},
		                        {"unit", i == 3 ? tr("days") : QStringLiteral("AU/day\u00b2")},
		                        {"value", used ? values[i] : missing},
		                        {"sigma", sigmas[i]},
		                        {"used", used},
		                        {"estimated", estimated},
		                        {"status", !used       ? tr("Not used")
		                                   : estimated ? tr("Estimated")
		                                               : tr("Fixed")}});
	}
	return rows;
}
