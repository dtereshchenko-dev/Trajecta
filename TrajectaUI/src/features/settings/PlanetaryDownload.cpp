#include "PlanetaryDownload.h"

#include "orbital_core/DE440Source.h"
#include "orbital_core/RuntimeData.h"
#include "orbital_core/Types.h"

#include <QDir>
#include <QFile>
#include <QFileInfo>
#include <QNetworkReply>
#include <QNetworkRequest>
#include <QSaveFile>
#include <QSettings>
#include <QUrl>
#include <QUuid>
#include <QtConcurrent/QtConcurrentRun>
#include <algorithm>
#include <cmath>
#include <filesystem>

namespace {
	constexpr auto kActive = "dataSources/planetaryActive";
	constexpr auto kPending = "dataSources/planetaryPending";
	constexpr auto kPrevious = "dataSources/planetaryPrevious";
	constexpr auto kCleanup = "dataSources/planetaryCleanup";
	constexpr auto kLegacyActivePath = "dataSources/planetaryActivePath";
	constexpr auto kPendingPath = "dataSources/planetaryPendingPath";
	constexpr auto kPendingSize = "dataSources/planetaryPendingSize";
	constexpr auto kPendingModified = "dataSources/planetaryPendingModified";
	QString s_startupMessage;

	QString directory() { return QString::fromStdWString(orbital_core::ephemerisDataDirectory().wstring()); }

	QString filename(int version)
	{
		return version == 441 ? QStringLiteral("linux_m13000p17000.441") : QStringLiteral("linux_p1550p2650.440");
	}

	QString installedPath(int version) { return QDir(directory()).filePath(filename(version)); }

	QString versionPathKey(int version) { return QStringLiteral("dataSources/planetaryPath%1").arg(version); }

	QString ownedPathKey(int version) { return QStringLiteral("dataSources/planetaryOwnedPath%1").arg(version); }

	QString ownedSizeKey(int version) { return QStringLiteral("dataSources/planetaryOwnedSize%1").arg(version); }

	QString ownedModifiedKey(int version)
	{
		return QStringLiteral("dataSources/planetaryOwnedModified%1").arg(version);
	}

	qint64 expectedSize(int version) { return version == 441 ? 2788676624LL : 102272352LL; }

	QByteArray expectedHash(int version)
	{
		return QByteArray::fromHex(version == 441 ? "476096486def4e41bfceb29aa27f50784da0bce318902bcf7b88caad058cd4da"
		                                          : "29915576d0a6555766b99485ac3056ee415e86df4fce282611c31afb329ad062");
	}

	QString localPath(int version, const QHash<QString, QDateTime>& rejectedFiles = {})
	{
		const QDir base(QString::fromStdWString(getExecutableDir().wstring()));
		const auto bundled = base.filePath(filename(version));
		const auto remembered = QSettings().value(versionPathKey(version)).toString();
		QStringList candidates{remembered, installedPath(version), bundled};
		const QDir managed(directory());
		for (const auto& name : managed.entryList({QStringLiteral("DE%1-*.dat").arg(version)}, QDir::Files, QDir::Time))
			candidates.append(managed.filePath(name));
		for (const auto& path : candidates) {
			const QFileInfo file(path);
			if (file.isFile() && file.isReadable() && file.size() == expectedSize(version) &&
			    (!rejectedFiles.contains(file.filePath()) ||
			     rejectedFiles.value(file.filePath()) != file.lastModified()))
				return path;
		}
		return {};
	}

	bool validVersion(int version) { return version == 440 || version == 441; }

	bool matchesVerifiedFile(const QSettings& settings)
	{
		const QFileInfo file(settings.value(kPendingPath).toString());
		return file.isFile() && file.isReadable() && file.size() == settings.value(kPendingSize, -1).toLongLong() &&
		       file.lastModified().toMSecsSinceEpoch() == settings.value(kPendingModified, -1).toLongLong();
	}

	std::unique_ptr<DE440Source> openSource(const QString& path)
	{
		const auto utf8 = path.toUtf8();
		return std::make_unique<DE440Source>(std::string_view(utf8.constData(), static_cast<size_t>(utf8.size())));
	}

	void migrateLegacyActivePath(QSettings& settings)
	{
		if (!settings.contains(kLegacyActivePath))
			return;
		const QString path = settings.value(kLegacyActivePath).toString();
		int version = settings.value(kActive, 0).toInt();
		if (!validVersion(version) && !path.isEmpty()) {
			const auto source = openSource(path);
			if (!source->isAvailable() || !validVersion(source->version()))
				return;
			version = source->version();
			settings.setValue(kActive, version);
		}
		if (validVersion(version)) {
			if (!path.isEmpty() && QDir::cleanPath(path) != QDir::cleanPath(installedPath(version)))
				settings.setValue(versionPathKey(version), path);
			else
				settings.remove(versionPathKey(version));
		}
		settings.remove(kLegacyActivePath);
		settings.sync();
	}

	bool validateEphemeris(const QString& path, int version, const PlanetaryDownload::CancelCallback& cancel,
	                       bool& interrupted)
	{
		const auto shouldStop = [&] {
			if (!cancel || !cancel())
				return false;
			interrupted = true;
			return true;
		};
		if (shouldStop())
			return false;
		auto source = openSource(path);
		if (!source->isAvailable() || source->version() != version || source->endJd() <= source->startJd())
			return false;
		try {
			for (const double jd : {source->startJd() + 1.0, 2451545.0, source->endJd() - 1.0}) {
				const auto state = source->queryJD(EphemerisPlanet::Mars, jd);
				if (!std::isfinite(state.R.x) || !std::isfinite(state.R.y) || !std::isfinite(state.R.z))
					return false;
			}
		} catch (...) {
			return false;
		}
		return !shouldStop();
	}

	bool verifyFile(const QString& path, int version, const PlanetaryDownload::ProgressCallback& progress,
	                const PlanetaryDownload::CancelCallback& cancel, bool& interrupted)
	{
		const auto shouldStop = [&] {
			if (!cancel || !cancel())
				return false;
			interrupted = true;
			return true;
		};
		if (shouldStop())
			return false;
		QFile file(path);
		if (!file.open(QIODevice::ReadOnly) || file.size() != expectedSize(version))
			return false;
		const auto initialModified = QFileInfo(file).lastModified();
		QCryptographicHash hash(QCryptographicHash::Sha256);
		const auto total = file.size();
		qint64 completed = 0;
		if (progress)
			progress({completed, total});
		while (!file.atEnd()) {
			if (shouldStop())
				return false;
			const auto bytes = file.read(1024 * 1024);
			if (bytes.isEmpty())
				return false;
			hash.addData(bytes);
			completed += bytes.size();
			if (progress)
				progress({completed, total});
		}
		if (shouldStop() || completed != total || file.error() != QFileDevice::NoError ||
		    hash.result() != expectedHash(version) || QFileInfo(path).size() != total ||
		    QFileInfo(path).lastModified() != initialModified)
			return false;
		file.close();
		return validateEphemeris(path, version, cancel, interrupted);
	}

	void cleanupPrevious(QSettings& settings)
	{
		if (settings.contains(kCleanup)) {
			settings.remove(kCleanup);
			settings.sync();
		}
	}

	void clearFailedPending(QSettings& settings)
	{
		for (const auto* key : {kPending, kPendingPath, kPendingSize, kPendingModified, kPrevious})
			settings.remove(key);
		settings.sync();
	}

	std::unique_ptr<DE440Source> openActive(const QSettings& settings)
	{
		const int active = settings.value(kActive, 0).toInt();
		if (validVersion(active)) {
			const QString legacyPath = settings.value(versionPathKey(active)).toString();
			if (!legacyPath.isEmpty()) {
				auto source = openSource(legacyPath);
				if (source->isAvailable() && source->version() == active)
					return source;
			}
			return openSource(installedPath(active));
		}
		const QString legacyPath = settings.value(kLegacyActivePath).toString();
		if (!legacyPath.isEmpty()) {
			auto source = openSource(legacyPath);
			if (source->isAvailable())
				return source;
		}
		return std::make_unique<DE440Source>();
	}
}  // namespace

bool planetary_download_detail::installVerifiedFile(const QString& source, const QString& destination, QString* error)
{
#ifdef Q_OS_WIN
	const auto sourcePath = std::filesystem::path(source.toStdWString());
	const auto destinationPath = std::filesystem::path(destination.toStdWString());
#else
	const auto sourcePath = std::filesystem::path(QFile::encodeName(source).toStdString());
	const auto destinationPath = std::filesystem::path(QFile::encodeName(destination).toStdString());
#endif
	std::error_code ec;
	std::filesystem::create_hard_link(sourcePath, destinationPath, ec);
	if (ec) {
		if (error)
			*error = QFileInfo::exists(destination)
			             ? QObject::tr("The destination file already exists and was not replaced: %1").arg(destination)
			             : QObject::tr("Cannot install the verified ephemeris: %1")
			                   .arg(QString::fromStdString(ec.message()));
		return false;
	}
	if (!QFile::remove(source)) {
		if (error)
			*error =
			    QObject::tr("The ephemeris was installed, but the temporary file could not be removed: %1").arg(source);
		return false;
	}
	return true;
}

int PlanetaryDownload::pendingVersion()
{
	QSettings settings;
	settings.setFallbacksEnabled(false);
	const int version = settings.value(kPending, 0).toInt();
	return validVersion(version) ? version : 0;
}

QString PlanetaryDownload::verifiedPendingPath()
{
	QSettings settings;
	settings.setFallbacksEnabled(false);
	const int version = settings.value(kPending, 0).toInt();
	if (!validVersion(version) || !matchesVerifiedFile(settings) ||
	    QFileInfo(settings.value(kPendingPath).toString()).size() != expectedSize(version))
		return {};
	return settings.value(kPendingPath).toString();
}

std::unique_ptr<DE440Source> PlanetaryDownload::createSource(const ProgressCallback& progress,
                                                             const CancelCallback& cancel)
{
	s_startupMessage.clear();
	QSettings settings;
	settings.setFallbacksEnabled(false);
	migrateLegacyActivePath(settings);
	const int pendingVersion = settings.value(kPending, 0).toInt();
	const QString pendingPath = settings.value(kPendingPath).toString();
	if (validVersion(pendingVersion) && pendingPath.isEmpty()) {
		clearFailedPending(settings);
		s_startupMessage = QObject::tr("The previous ephemeris selection was not applied. Select it again in Data sources.");
		return openActive(settings);
	}
	if (validVersion(pendingVersion) && !pendingPath.isEmpty()) {
		bool interrupted = cancel && cancel();
		bool verified = !interrupted && matchesVerifiedFile(settings);
		if (!verified && !interrupted)
			verified = verifyFile(pendingPath, pendingVersion, progress, cancel, interrupted);
		if (verified && cancel && cancel()) {
			verified = false;
			interrupted = true;
		}
		if (verified) {
			auto candidate = openSource(pendingPath);
			if (candidate->isAvailable() && candidate->version() == pendingVersion) {
				const QString pathKey = versionPathKey(pendingVersion);
				const QStringList keys{kActive,      pathKey,          kPending,  kPendingPath,
				                       kPendingSize, kPendingModified, kPrevious, kCleanup};
				QVariantMap previous;
				for (const auto& key : keys)
					if (settings.contains(key))
						previous.insert(key, settings.value(key));
				settings.setValue(kActive, pendingVersion);
				if (QDir::cleanPath(pendingPath) == QDir::cleanPath(installedPath(pendingVersion)))
					settings.remove(pathKey);
				else
					settings.setValue(pathKey, pendingPath);
				for (const auto* key : {kPending, kPendingPath, kPendingSize, kPendingModified, kPrevious, kCleanup})
					settings.remove(key);
				settings.sync();
				if (settings.status() == QSettings::NoError)
					return candidate;
				for (const auto& key : keys) {
					if (previous.contains(key))
						settings.setValue(key, previous.value(key));
					else
						settings.remove(key);
				}
				settings.sync();
				s_startupMessage =
				    QObject::tr("The ephemeris selection could not be saved; the previous source was retained.");
				return openActive(settings);
			}
		}
		s_startupMessage =
		    interrupted
		        ? QObject::tr(
		              "Ephemeris verification was cancelled; the previous source remains selected. Restart to retry.")
		        : QObject::tr("The selected ephemeris could not be verified; the previous source remains selected.");
		if (!interrupted)
			clearFailedPending(settings);
		return openActive(settings);
	}
	cleanupPrevious(settings);
	return openActive(settings);
}

QString PlanetaryDownload::startupMessage() { return s_startupMessage; }

PlanetaryDownload::PlanetaryDownload(QObject* parent) : QObject(parent), m_message(startupMessage())
{
	m_localProgressTimer.setInterval(100);
	connect(&m_localProgressTimer, &QTimer::timeout, this, [this] {
		m_message = tr("Verifying DE%1: %2 / %3 MiB")
		                .arg(m_target)
		                .arg(m_localReceived.load() / 1048576.0, 0, 'f', 1)
		                .arg(m_expectedSize / 1048576.0, 0, 'f', 1);
		emit changed();
	});
	connect(&m_localWatcher, &QFutureWatcherBase::finished, this, &PlanetaryDownload::finishLocal);
}

PlanetaryDownload::~PlanetaryDownload()
{
	m_localCancel.store(true);
	m_localWatcher.disconnect(this);
	m_localWatcher.waitForFinished();
	if (m_reply) {
		m_reply->disconnect(this);
		m_reply->abort();
	}
	if (m_file)
		m_file->cancelWriting();
	if (m_downloaded && !m_downloadPath.isEmpty())
		QFile::remove(m_downloadPath);
}

int PlanetaryDownload::activeVersion() const
{
	const auto* source = dynamic_cast<const DE440Source*>(getDefaultEphemerisSource());
	return source && source->isAvailable() ? source->version() : 0;
}

int PlanetaryDownload::selectedVersion() const
{
	if (validVersion(m_selectedVersion))
		return m_selectedVersion;
	const int next = pendingVersion();
	return validVersion(next) ? next : validVersion(activeVersion()) ? activeVersion() : 440;
}

int PlanetaryDownload::targetVersion() const
{
	if (running())
		return m_target;
	if (pending())
		return pendingVersion();
	return validVersion(m_selectedVersion) ? m_selectedVersion : (activeVersion() == 440 ? 441 : 440);
}

void PlanetaryDownload::setSelectedVersion(int version)
{
	if (!validVersion(version) || running() || version == m_selectedVersion)
		return;
	m_selectedVersion = version;
	refresh();
}

bool PlanetaryDownload::localAvailable() const { return !localPath(targetVersion(), m_rejectedFiles).isEmpty(); }

bool PlanetaryDownload::selectedAvailable() const
{
	return validVersion(selectedVersion()) && !localPath(selectedVersion(), m_rejectedFiles).isEmpty();
}

bool PlanetaryDownload::selectedRemovable() const
{
	const int version = selectedVersion();
	if (!validVersion(version) || version == activeVersion() || running() || pending())
		return false;
	QSettings settings;
	const QFileInfo file(settings.value(ownedPathKey(version)).toString());
	const QDir parent(directory());
	const auto* active = dynamic_cast<const DE440Source*>(getDefaultEphemerisSource());
	if (active && active->isAvailable() &&
	    QFileInfo(QString::fromStdString(active->sourcePath())).canonicalFilePath() == file.canonicalFilePath())
		return false;
	return file.isFile() && !file.isSymLink() && !file.canonicalFilePath().isEmpty() &&
	       file.size() == settings.value(ownedSizeKey(version), -1).toLongLong() &&
	       file.lastModified().toMSecsSinceEpoch() == settings.value(ownedModifiedKey(version), -1).toLongLong() &&
	       !parent.canonicalPath().isEmpty() && file.canonicalPath() == parent.canonicalPath();
}

bool PlanetaryDownload::pending() const { return validVersion(QSettings().value(kPending, 0).toInt()); }

double PlanetaryDownload::progress() const
{
	if (m_localRunning && m_downloaded)
		return 1.0;
	const auto received = m_localRunning ? m_localReceived.load() : m_received;
	return m_expectedSize > 0 ? std::min(1.0, static_cast<double>(received) / m_expectedSize) : 0.0;
}

void PlanetaryDownload::start() { begin(false); }

void PlanetaryDownload::useLocal() { begin(true); }

void PlanetaryDownload::applySelection()
{
	if (!validVersion(selectedVersion()) || running())
		return;
	m_selectedVersion = selectedVersion();
	if (pending()) {
		if (m_selectedVersion == pendingVersion())
			return;
		discardPending();
		if (pending())
			return;
	}
	if (m_selectedVersion == activeVersion())
		return;
	begin(localAvailable());
}

void PlanetaryDownload::removeSelected()
{
	if (!selectedRemovable())
		return;
	const int version = selectedVersion();
	QSettings settings;
	const QString path = settings.value(ownedPathKey(version)).toString();
	if (!QFile::remove(path)) {
		m_message = tr("Cannot remove DE%1; the file is still in use or unavailable.").arg(version);
	} else {
		settings.remove(ownedPathKey(version));
		settings.remove(ownedSizeKey(version));
		settings.remove(ownedModifiedKey(version));
		if (settings.value(versionPathKey(version)).toString() == path)
			settings.remove(versionPathKey(version));
		settings.sync();
		m_message = tr("DE%1 removed.").arg(version);
	}
	refresh();
}

void PlanetaryDownload::begin(bool local)
{
	if (running() || pending())
		return;
	m_target = targetVersion();
	m_expectedSize = expectedSize(m_target);
	m_expectedHash = expectedHash(m_target);
	m_received = 0;
	m_cancelled = false;
	m_failure.clear();
	m_downloaded = false;
	m_hash.reset();
	if (directory().isEmpty() || !QDir().mkpath(directory())) {
		m_message = tr("Cannot create the ephemeris directory.");
		emit changed();
		return;
	}
	if (local && !localAvailable()) {
		m_message = tr("The local DE%1 file is missing or incomplete.").arg(m_target);
		emit changed();
		return;
	}
	if (local) {
		beginLocal(localPath(m_target, m_rejectedFiles));
		return;
	}
	do {
		const auto unique = QUuid::createUuid().toString(QUuid::WithoutBraces);
		m_downloadPath = QDir(directory()).filePath(QStringLiteral(".%1.%2.part").arg(filename(m_target), unique));
	} while (QFileInfo::exists(m_downloadPath));
	m_file = std::make_unique<QSaveFile>(m_downloadPath);
	m_file->setDirectWriteFallback(false);
	if (!m_file->open(QIODevice::WriteOnly)) {
		m_message = tr("Cannot create the temporary file: %1").arg(m_file->errorString());
		m_file.reset();
		emit changed();
		return;
	}
	const QUrl url(
	    QStringLiteral("https://ssd.jpl.nasa.gov/ftp/eph/planets/Linux/de%1/%2").arg(m_target).arg(filename(m_target)));
	QNetworkRequest request(url);
	request.setAttribute(QNetworkRequest::RedirectPolicyAttribute, QNetworkRequest::NoLessSafeRedirectPolicy);
	request.setTransferTimeout(60000);
	m_reply = m_network.get(request);
	m_reply->setReadBufferSize(1024 * 1024);
	connect(m_reply, &QIODevice::readyRead, this, &PlanetaryDownload::consume);
	connect(m_reply, &QNetworkReply::finished, this, &PlanetaryDownload::finish);
	m_message = tr("Downloading DE%1...").arg(m_target);
	emit changed();
}

void PlanetaryDownload::beginLocal(const QString& source)
{
	const auto expectedSize = m_expectedSize;
	const auto target = m_target;
	const bool downloaded = m_downloaded;
	m_localReceived.store(0);
	m_localCancel.store(false);
	m_localRunning = true;
	m_message = downloaded ? tr("Preparing DE%1...").arg(target) : tr("Verifying DE%1...").arg(target);
	if (!downloaded)
		m_localProgressTimer.start();
	emit changed();
	m_localWatcher.setFuture(QtConcurrent::run([this, source, expectedSize, target, downloaded] {
		LocalResult result;
		result.sourcePath = source;
		const QFileInfo before(source);
		result.size = before.size();
		result.modified = before.lastModified().toMSecsSinceEpoch();
		bool interrupted = false;
		const auto cancel = [this] { return m_localCancel.load(); };
		bool valid = false;
		if (result.size == expectedSize) {
			if (downloaded) {
				valid = validateEphemeris(source, target, cancel, interrupted);
			} else {
				valid = verifyFile(source, target,
				                   [this](const VerificationProgress& p) { m_localReceived.store(p.completed); },
				                   cancel, interrupted);
			}
		}
		const QFileInfo after(source);
		if (!valid || after.size() != result.size || after.lastModified().toMSecsSinceEpoch() != result.modified) {
			if (interrupted || m_localCancel.load()) {
				result.cancelled = true;
				return result;
			}
			result.verificationFailed = true;
			result.error = tr("DE%1 verification failed; the current ephemeris was not changed.").arg(target);
			return result;
		}
		return result;
	}));
}

bool PlanetaryDownload::markPending(const QString& path, qint64 size, qint64 modified)
{
	const QFileInfo file(path);
	if (!file.isFile() || file.size() != size || file.lastModified().toMSecsSinceEpoch() != modified) {
		m_message = tr("The ephemeris changed during verification; the current source was not changed.");
		return false;
	}
	QSettings settings;
	const QStringList keys{kPending,
	                       kPendingPath,
	                       kPendingSize,
	                       kPendingModified,
	                       ownedPathKey(m_target),
	                       ownedSizeKey(m_target),
	                       ownedModifiedKey(m_target)};
	QVariantMap previous;
	for (const auto& key : keys)
		if (settings.contains(key))
			previous.insert(key, settings.value(key));
	settings.setValue(kPending, m_target);
	settings.setValue(kPendingPath, file.absoluteFilePath());
	settings.setValue(kPendingSize, size);
	settings.setValue(kPendingModified, modified);
	if (m_downloaded) {
		settings.setValue(ownedPathKey(m_target), file.absoluteFilePath());
		settings.setValue(ownedSizeKey(m_target), size);
		settings.setValue(ownedModifiedKey(m_target), modified);
	}
	settings.sync();
	if (settings.status() != QSettings::NoError) {
		for (const auto& key : keys) {
			if (previous.contains(key))
				settings.setValue(key, previous.value(key));
			else
				settings.remove(key);
		}
		settings.sync();
		m_message = tr("Cannot save the pending replacement; the current ephemeris was not changed.");
		return false;
	}
	m_message.clear();
	return true;
}

void PlanetaryDownload::finishLocal()
{
	const auto result = m_localWatcher.result();
	m_localProgressTimer.stop();
	m_localRunning = false;
	bool staged = false;
	if (result.cancelled)
		m_message = tr("Replacement cancelled; the current ephemeris was not changed.");
	else if (!result.error.isEmpty()) {
		m_message = result.error;
		if (result.verificationFailed) {
			const QFileInfo rejected(result.sourcePath);
			m_rejectedFiles.insert(rejected.filePath(), rejected.lastModified());
		}
	} else if (m_downloaded) {
		const QString destination = installedPath(m_target);
		if (planetary_download_detail::installVerifiedFile(result.sourcePath, destination, &m_message)) {
			const QFileInfo installed(destination);
			staged = markPending(destination, installed.size(), installed.lastModified().toMSecsSinceEpoch());
		}
	} else {
		staged = markPending(result.sourcePath, result.size, result.modified);
	}
	if (m_downloaded && QFileInfo::exists(m_downloadPath))
		QFile::remove(m_downloadPath);
	emit changed();
	if (staged)
		emit installed();
}

void PlanetaryDownload::cancel()
{
	if (m_localRunning)
		m_localCancel.store(true);
	if (m_reply) {
		m_cancelled = true;
		m_reply->abort();
	}
}

void PlanetaryDownload::discardPending()
{
	if (running())
		return;
	QSettings settings;
	const int version = settings.value(kPending, 0).toInt();
	if (!validVersion(version))
		return;
	settings.remove(kPending);
	settings.remove(kPrevious);
	settings.remove(kPendingPath);
	settings.remove(kPendingSize);
	settings.remove(kPendingModified);
	settings.sync();
	if (settings.status() != QSettings::NoError) {
		m_message = tr("Cannot discard the pending replacement.");
	} else {
		m_message = tr("Replacement discarded; the current ephemeris was not changed.");
	}
	emit changed();
}

void PlanetaryDownload::consume()
{
	if (!m_reply || !m_file || m_cancelled || !m_failure.isEmpty())
		return;
	while (m_reply->bytesAvailable() > 0) {
		const auto chunk = m_reply->read(256 * 1024);
		if (chunk.isEmpty())
			break;
		if (m_received > m_expectedSize - chunk.size()) {
			m_failure = tr("The file is larger than expected.");
			if (!m_finishing)
				m_reply->abort();
			return;
		}
		if (m_file->write(chunk) != chunk.size()) {
			m_failure = tr("Cannot write the file: %1").arg(m_file->errorString());
			if (!m_finishing)
				m_reply->abort();
			return;
		}
		m_hash.addData(chunk);
		m_received += chunk.size();
	}
	m_message = tr("%1 / %2 MiB").arg(m_received / 1048576.0, 0, 'f', 1).arg(m_expectedSize / 1048576.0, 0, 'f', 1);
	emit changed();
}

void PlanetaryDownload::finish()
{
	if (!m_reply)
		return;
	m_finishing = true;
	consume();
	const auto status = m_reply->attribute(QNetworkRequest::HttpStatusCodeAttribute).toInt();
	const auto url = m_reply->url();
	if (m_cancelled)
		m_message = tr("Replacement cancelled; the current ephemeris was not changed.");
	else if (!m_failure.isEmpty())
		m_message = m_failure;
	else if (m_reply->error() != QNetworkReply::NoError)
		m_message = tr("Transfer failed: %1").arg(m_reply->errorString());
	else if (status != 200 || url.scheme() != "https" || url.host() != "ssd.jpl.nasa.gov")
		m_message = tr("Unexpected transfer source.");
	else if (m_received != m_expectedSize || m_hash.result() != m_expectedHash)
		m_message = tr("DE%1 verification failed; the current ephemeris was not changed.").arg(m_target);
	else if (!m_file->commit())
		m_message = tr("Cannot save the ephemeris: %1").arg(m_file->errorString());
	else {
		m_file.reset();
		m_reply->deleteLater();
		m_reply = nullptr;
		m_finishing = false;
		m_downloaded = true;
		beginLocal(m_downloadPath);
		return;
	}
	if (m_file)
		m_file->cancelWriting();
	m_file.reset();
	m_reply->deleteLater();
	m_reply = nullptr;
	m_finishing = false;
	emit changed();
}
