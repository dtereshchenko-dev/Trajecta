#include <QApplication>
#include <QQmlApplicationEngine>
#include <QQuickStyle>
#include <QIcon>
#include <QStandardPaths>
#include <QDir>
#include "settings/FitSettingsAggregator.h"
#include "settings/SettingsStorage.h"
#include "features/settings/PlanetaryDownload.h"
#include "orbital_core/Types.h"
#include "orbital_core/DE440Source.h"
#include "orbital_core/SpkReader.h"
#include "orbital_core/RuntimeData.h"
#include "logger/Logger.h"
#include "app/ApplicationSession.h"
#include <memory>
#ifdef Q_OS_WIN
#include "app/TaskbarProgress.h"
#include <QWindow>
#endif

int main(int argc, char* argv[])
{
#if defined(Q_OS_WIN) && defined(_MSC_VER)
	if (!qEnvironmentVariableIsSet("OMP_WAIT_POLICY"))
		qputenv("OMP_WAIT_POLICY", "PASSIVE");
#endif
	QApplication app(argc, argv);
	app.setOrganizationName("Trajecta");
	app.setApplicationName("Trajecta");
	app.setApplicationDisplayName("Trajecta");
	app.setApplicationVersion(QStringLiteral(TRAJECTA_VERSION));
	bool createdEmptySettings = false;
	if (!SettingsStorage::initialize(&createdEmptySettings))
		qWarning("Could not migrate settings to INI; using the existing settings store");

	getExecutableDir() = QCoreApplication::applicationDirPath().toStdWString();

	auto logDir = QStandardPaths::writableLocation(QStandardPaths::AppLocalDataLocation);
	if (!logDir.isEmpty()) {
		orbital_core::setObservatoryDataDirectory(QDir(logDir).filePath("observatories").toStdWString());
		orbital_core::setEphemerisDataDirectory(QDir(logDir).filePath("ephemerides").toStdWString());
		orbital_core::setEarthPckDataDirectory(QDir(logDir).filePath("earth_orientation").toStdWString());
	}
	EarthPckUpdate::applyPending();
	QDir().mkpath(logDir + "/log");
	Logger::setLogFile((logDir + "/log/process.log").toStdString());
	app.setWindowIcon(QIcon(":/qt/qml/TrajectaUI/resources/icons/workspace/app-logo.svg"));

	auto planetarySource = PlanetaryDownload::createSource();
	setDefaultEphemerisSource(planetarySource.get());

	SpkReader sb441;
	setDefaultAsteroidSource(&sb441);

	QQuickStyle::setStyle("Basic");

	FitSettingsAggregator settings;
	settings.load();
	if (createdEmptySettings)
		settings.save();

	ApplicationSession session(settings);
	session.applicationUpdate()->check();
	session.dataSources()->checkUpdates();
	QQmlApplicationEngine engine;
	engine.setInitialProperties({{"session", QVariant::fromValue(&session)}});

	QObject::connect(
	    &engine, &QQmlApplicationEngine::objectCreationFailed, &app, []() { QCoreApplication::exit(-1); },
	    Qt::QueuedConnection);
	engine.loadFromModule("TrajectaUI", "WorkspaceWindow");

#ifdef Q_OS_WIN
	std::unique_ptr<TaskbarProgress> taskbar;
	QMetaObject::Connection taskbarConnection;
	if (!engine.rootObjects().isEmpty()) {
		if (auto* window = qobject_cast<QWindow*>(engine.rootObjects().front())) {
			taskbar = std::make_unique<TaskbarProgress>(window);
			taskbarConnection = QObject::connect(&session, &ApplicationSession::changed, &app,
			                                     [&session, &taskbar] { taskbar->setBusy(session.busy()); });
		}
	}
#endif

	const int result = app.exec();
#ifdef Q_OS_WIN
	QObject::disconnect(taskbarConnection);
#endif
	return result;
}
