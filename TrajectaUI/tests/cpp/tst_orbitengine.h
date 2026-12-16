#ifndef TST_ORBITENGINE_H
#define TST_ORBITENGINE_H

#include <QTest>
#include <QSignalSpy>
#include <QTemporaryDir>
#include <QFile>
#include <QScopeGuard>
#include "controllers/OrbitEngine.h"
#include "controllers/OrbitWorker.h"
#include "app/ApplicationSession.h"
#include "io/InitialOrbitFile.h"
#include "orbital_core/TimeScale.h"
#include "settings/FitSettingsAggregator.h"
#include "settings/PerturbationsSettings.h"
#include <orbital_core/IEphemerisSource.h>
#include <orbital_core/DE440Source.h>
#include <orbital_core/SpkReader.h>
#include <cmath>
#include <limits>

class TestOrbitEngine : public QObject {
	Q_OBJECT

   private slots:

	void initialOrbitJsonValidatesAndConverts()
	{
		QTemporaryDir dir;
		QVERIFY(dir.isValid());
		QFile example(dir.filePath("initial.json"));
		QVERIFY(example.open(QIODevice::WriteOnly));
		example.write(
		    R"({"epoch":{"value":2454710.89569572,"format":"JD","scale":"TT"},"center":"Sun","frame":"EQUM J2000","position_unit":"AU","velocity_unit":"AU/day","position":[19.862281161512,-2.970386735580,-1.623653843960],"velocity":[0.000396154933000,0.003119632771205,0.001330949998025]})");
		example.close();
		const auto orbit = readInitialOrbitFile(example.fileName());
		QVERIFY(orbit);
		const double expected = orbital_core::time::toMjdTdb(54710.39569572, orbital_core::time::Scale::TT);
		QVERIFY(std::abs(orbit->epochMjd() - expected) < 1e-9);
		QVERIFY(std::abs(orbit->getR().x - 19.862281161512) < 1e-12);
		QVERIFY(std::abs(orbit->getR().y - (-3.370)) < 0.01);
		QFile invalid(dir.filePath("invalid.json"));
		QVERIFY(invalid.open(QIODevice::WriteOnly));
		invalid.write(
		    R"({"epoch":{"value":2454710.0,"format":"JD","scale":"GPS"},"center":"Sun","frame":"EQUM J2000","position_unit":"AU","velocity_unit":"AU/day","position":[1,2,3],"velocity":[0.01,0.02,0.03]})");
		invalid.close();
		QVERIFY_EXCEPTION_THROWN((void)readInitialOrbitFile(invalid.fileName()), std::invalid_argument);
	}

	void earthCenteredStateConvertsUnitsTimeAndFrame()
	{
		class EarthEphemeris final : public IEphemerisSource {
		   public:
			double queriedMjd{};
			bool available{true};
			bool fail{};

			EphemerisRecord queryJD(EphemerisPlanet planet, double jd) override
			{
				return queryMjd(planet, orbital_core::time::mjdFromJd(jd));
			}

			EphemerisRecord queryMjd(EphemerisPlanet planet, double mjd) override
			{
				if (planet != EphemerisPlanet::Earth || fail)
					throw EphemerisError("No coverage");
				queriedMjd = mjd;
				return {orbital_core::time::jdFromMjd(mjd), {1., 2., 3.}, {0.01, 0.02, 0.03}};
			}

			std::vector<EphemerisRecord> fetchWindow(EphemerisPlanet, double, int) override { return {}; }

			bool isAvailable() const override { return available; }

			std::string name() const override { return "test"; }
		};

		QTemporaryDir dir;
		QVERIFY(dir.isValid());
		const QString path = dir.filePath("object_init_state.json");
		QFile file(path);
		QVERIFY(file.open(QIODevice::WriteOnly));
		file.write(
		    R"({"epoch":{"value":57754.0,"format":"MJD","scale":"UTC"},"center":"Earth","frame":"EQUM J2000","position_unit":"km","velocity_unit":"km/s","position":[1000,2000,3000],"velocity":[1,2,3]})");
		file.close();
		EarthEphemeris ephemeris;
		auto* previous = getDefaultEphemerisSource();
		const auto restore = qScopeGuard([&] { setDefaultEphemerisSource(previous); });
		setDefaultEphemerisSource(&ephemeris);
		const auto orbit = readInitialOrbitForObservations(dir.filePath("object.psv"));
		QVERIFY(orbit);
		const double tt = 57754.0 + 69.184 / Constants::SECONDS_PER_DAY;
		const double tdb = orbital_core::time::toMjdTdb(tt, orbital_core::time::Scale::TT);
		QVERIFY(std::abs(ephemeris.queriedMjd - tdb) < 1e-10);
		QVERIFY(std::abs(orbit->epochMjd() - tdb) < 1e-10);
		const double c = std::cos(Constants::EARTH_INCL), s = std::sin(Constants::EARTH_INCL);
		const double auKm = Constants::AU_IN_METERS / 1000.0;
		const Vec3D expectedR(1. + 1000. / auKm, 2. + (c * 2000. + s * 3000.) / auKm,
		                      3. + (-s * 2000. + c * 3000.) / auKm);
		const Vec3D expectedV(0.01 + Constants::SECONDS_PER_DAY / auKm,
		                      0.02 + (c * 2. + s * 3.) * Constants::SECONDS_PER_DAY / auKm,
		                      0.03 + (-s * 2. + c * 3.) * Constants::SECONDS_PER_DAY / auKm);
		QVERIFY((orbit->getR() - expectedR).magnitude() < 1e-12);
		QVERIFY((orbit->getV() * Constants::GAUSS_K - expectedV).magnitude() < 1e-12);
		QVERIFY(file.open(QIODevice::WriteOnly | QIODevice::Truncate));
		file.write(
		    R"({"epoch":{"value":2457754.5,"format":"JD","scale":"UTC"},"center":"Earth","frame":"ECLM J2000","position_unit":"AU","velocity_unit":"AU/day","position":[0.001,0.002,0.003],"velocity":[0.004,0.005,0.006]})");
		file.close();
		const auto ecliptic = readInitialOrbitForObservations(dir.filePath("object.psv"));
		QVERIFY(ecliptic);
		QVERIFY((ecliptic->getR() - Vec3D(1.001, 2.002, 3.003)).magnitude() < 1e-12);
		QVERIFY((ecliptic->getV() * Constants::GAUSS_K - Vec3D(0.014, 0.025, 0.036)).magnitude() < 1e-12);
		QVERIFY(std::abs(ecliptic->epochMjd() - tdb) < 1e-10);
		ephemeris.available = false;
		QVERIFY_EXCEPTION_THROWN((void)readInitialOrbitForObservations(dir.filePath("object.psv")),
		                         InitialOrbitEphemerisError);
		ephemeris.available = true;
		ephemeris.fail = true;
		QVERIFY_EXCEPTION_THROWN((void)readInitialOrbitForObservations(dir.filePath("object.psv")),
		                         InitialOrbitEphemerisError);
		setDefaultEphemerisSource(nullptr);
		QVERIFY_EXCEPTION_THROWN((void)readInitialOrbitForObservations(dir.filePath("object.psv")),
		                         InitialOrbitEphemerisError);
		QVERIFY(file.open(QIODevice::WriteOnly | QIODevice::Truncate));
		file.write(
		    R"({"epoch":{"value":35000,"format":"MJD","scale":"UTC"},"center":"Earth","frame":"ECLM J2000","position_unit":"km","velocity_unit":"km/s","position":[1,2,3],"velocity":[1,2,3]})");
		file.close();
		QVERIFY(!readInitialOrbitForObservations(dir.filePath("object.psv")));
	}

	void adjacentInitialStateIsOptionalAndReloaded()
	{
		QTemporaryDir dir;
		QVERIFY(dir.isValid());
		const QString observations = dir.filePath("object.v1.psv");
		const QString sidecar = dir.filePath("object.v1_init_state.json");
		QVERIFY(!readInitialOrbitForObservations(observations));
		QFile example(sidecar);
		QVERIFY(example.open(QIODevice::WriteOnly));
		example.write(
		    R"({"epoch":{"value":2454710.89569572,"format":"JD","scale":"TT"},"center":"Sun","frame":"EQUM J2000","position_unit":"AU","velocity_unit":"AU/day","position":[19.862281161512,-2.970386735580,-1.623653843960],"velocity":[0.000396154933000,0.003119632771205,0.001330949998025]})");
		example.close();
		const auto orbit = readInitialOrbitForObservations(observations);
		QVERIFY(orbit);
		QVERIFY(std::abs(orbit->getR().x - 19.862281161512) < 1e-12);
		QVERIFY(readInitialOrbitForObservations(dir.filePath("object.v1.xml")));
		QVERIFY(!readInitialOrbitForObservations(dir.filePath("other.psv")));
		QFile invalid(sidecar);
		QVERIFY(invalid.open(QIODevice::WriteOnly | QIODevice::Truncate));
		invalid.write("{invalid json");
		invalid.close();
		QVERIFY(!readInitialOrbitForObservations(observations));
		QVERIFY(QFile::remove(sidecar));
		QVERIFY(!readInitialOrbitForObservations(observations));
	}

	void unavailableEarthEphemerisIsReportedBeforeSolve()
	{
		QTemporaryDir dir;
		QVERIFY(dir.isValid());
		QFile observations(dir.filePath("object.psv"));
		QVERIFY(observations.open(QIODevice::WriteOnly));
		observations.close();
		QFile state(dir.filePath("object_init_state.json"));
		QVERIFY(state.open(QIODevice::WriteOnly));
		state.write(
		    R"({"epoch":{"value":57754,"format":"MJD","scale":"UTC"},"center":"Earth","frame":"ECLM J2000","position_unit":"km","velocity_unit":"km/s","position":[1000,2000,3000],"velocity":[1,2,3]})");
		state.close();
		FitSettingsAggregator settings;
		ApplicationSession session(settings);
		auto* previous = getDefaultEphemerisSource();
		const auto restore = qScopeGuard([&] { setDefaultEphemerisSource(previous); });
		setDefaultEphemerisSource(nullptr);
		QSignalSpy started(&session, &ApplicationSession::runStarted);
		QVERIFY(session.openInput(QUrl::fromLocalFile(observations.fileName())));
		QVERIFY(session.error().contains("Earth ephemeris is unavailable"));
		QVERIFY(!session.busy());
		QCOMPARE(started.count(), 0);
	}

	void obsoleteIntegratorAccuracySettingsAreIgnoredWithoutCleanup()
	{
		QTemporaryDir dir;
		QVERIFY(dir.isValid());
		QSettings saved(dir.filePath("settings.ini"), QSettings::IniFormat);
		saved.setValue("integratorTolerance", 1e-3);
		saved.setValue("rk4Tolerance", 1e-2);
		saved.setValue("integrator/initialStepDays", 2.0);

		PerturbationsSettings settings;
		settings.load(saved);
		QCOMPARE(settings.integratorInitialStepDays(), 2.0);
		QCOMPARE(settings.metaObject()->indexOfProperty("integratorTolerance"), -1);
		settings.save(saved);
		QCOMPARE(saved.value("integratorTolerance").toDouble(), 1e-3);
		QCOMPARE(saved.value("rk4Tolerance").toDouble(), 1e-2);
		QCOMPARE(saved.value("integrator/initialStepDays").toDouble(), 2.0);
	}

	void fitControlsReachWorkerConfig()
	{
		OptimizationSettings settings;
		settings.forceModel.relativity = orbital_core::RelativityMode::SunOuter;
		settings.forceModel.earthJ3 = false;
		settings.forceModel.rotatingEarthPole = false;
		const auto forces = OrbitWorker::makeFitConfig(settings).nbody.forceModel;
		QVERIFY(forces.relativity == orbital_core::RelativityMode::SunOuter);
		QVERIFY(!forces.earthJ3);
		QVERIFY(!forces.rotatingEarthPole);
		settings.useWeights = true;
		QVERIFY(OrbitWorker::makeFitConfig(settings).useWeights);
		settings.useWeights = false;
		QVERIFY(!OrbitWorker::makeFitConfig(settings).useWeights);
	}

	void explicitSettingsAndInitialState()
	{
		FitSettingsAggregator settings;
		OrbitEngine engine(settings);
		QVERIFY(engine.errorMessage().isEmpty());
		QVERIFY(engine.progressStatus().isEmpty());
		QCOMPARE(settings.metaObject()->indexOfProperty("lm"), -1);
		QCOMPARE(settings.metaObject()->indexOfProperty("impactMonitor"), -1);
	}

	void solutionKeepsSettingsAtFitStart()
	{
		QTemporaryDir directory;
		QVERIFY(directory.isValid());
		DE440Source ephemeris;
		if (!ephemeris.isAvailable())
			QSKIP("DE440 is not available");
		auto* previousEphemeris = getDefaultEphemerisSource();
		setDefaultEphemerisSource(&ephemeris);
		const auto originalDir = getExecutableDir();
		const QByteArray originalXdg = qgetenv("XDG_DATA_HOME");
		const bool hadXdg = qEnvironmentVariableIsSet("XDG_DATA_HOME");
		const auto restore = qScopeGuard([&] {
			setDefaultEphemerisSource(previousEphemeris);
			getExecutableDir() = originalDir;
			if (hadXdg)
				qputenv("XDG_DATA_HOME", originalXdg);
			else
				qunsetenv("XDG_DATA_HOME");
		});
		getExecutableDir() = std::filesystem::path(directory.path().toStdWString());
		qputenv("XDG_DATA_HOME", directory.path().toUtf8());
		FitSettingsAggregator settings;
		settings.perturbations()->setProperty("earthJ3", false);
		OrbitEngine engine(settings);
		QSignalSpy completed(&engine, &OrbitEngine::solutionReady);
		QSignalSpy failed(&engine, &OrbitEngine::errorMessageChanged);
		engine.loadFile(QDir(QStringLiteral(ORBITAL_UI_SOURCE_DIR)).filePath("../data/examples/NEO/2020VV.xml"));
		settings.perturbations()->setProperty("earthJ3", true);
		QTRY_VERIFY_WITH_TIMEOUT(!completed.isEmpty() || !failed.isEmpty(), 120000);
		QVERIFY2(failed.isEmpty(), qPrintable(engine.errorMessage()));
		const QString folder = completed.first().at(1).toString();
		QSettings snapshot(QDir(folder).filePath("Trajecta.ini"), QSettings::IniFormat);
		QVERIFY(QFile::exists(snapshot.fileName()));
		QVERIFY(snapshot.contains("forces/earthJ3"));
		QVERIFY(!snapshot.value("forces/earthJ3").toBool());
		QVERIFY(QSettings().value("forces/earthJ3").toBool());
	}

	void loadFailureAndCancellation()
	{
		FitSettingsAggregator settings;
		OrbitEngine engine(settings);
		QSignalSpy failed(&engine, &OrbitEngine::errorMessageChanged);
		QSignalSpy completed(&engine, &OrbitEngine::solutionReady);
		engine.loadFile("nonexistent-observations.xml");
		QTRY_COMPARE_WITH_TIMEOUT(failed.count(), 1, 10000);
		QVERIFY(!engine.errorMessage().isEmpty());
		QCOMPARE(completed.count(), 0);

		engine.loadFile("nonexistent-observations.xml");
		engine.cancel();
		QTRY_COMPARE_WITH_TIMEOUT(failed.count(), 2, 10000);
		QCOMPARE(completed.count(), 0);
	}

	void selectedSb441MustBeAvailableBeforeFit()
	{
		auto* previous = getDefaultAsteroidSource();
		setDefaultAsteroidSource(nullptr);
		const auto restore = qScopeGuard([&] { setDefaultAsteroidSource(previous); });
		FitSettingsAggregator settings;
		settings.perturbations()->setProperty("enabled", true);
		settings.perturbations()->setUseSb441(true);
		OrbitEngine engine(settings);
		QSignalSpy failed(&engine, &OrbitEngine::errorMessageChanged);
		QSignalSpy completed(&engine, &OrbitEngine::solutionReady);
		engine.loadFile("nonexistent-observations.xml");
		QCOMPARE(failed.count(), 1);
		QVERIFY(engine.errorMessage().contains("SB441"));
		QCOMPARE(completed.count(), 0);
		settings.perturbations()->setProperty("enabled", false);
		engine.loadFile("nonexistent-observations.xml");
		QTRY_COMPARE_WITH_TIMEOUT(failed.count(), 2, 10000);
		QVERIFY(!engine.errorMessage().contains("SB441"));
	}
};

#endif  // TST_ORBITENGINE_H
