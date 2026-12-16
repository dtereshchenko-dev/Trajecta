#pragma once

#include <QCryptographicHash>
#include <QDateTime>
#include <QFutureWatcher>
#include <QHash>
#include <QNetworkAccessManager>
#include <QObject>
#include <QQmlEngine>
#include <QTimer>
#include <atomic>
#include <functional>
#include <memory>

class DE440Source;
class QNetworkReply;
class QSaveFile;

namespace planetary_download_detail {
	// Installs a verified file without replacing an existing destination or copying its contents.
	bool installVerifiedFile(const QString& source, const QString& destination, QString* error = nullptr);
}  // namespace planetary_download_detail

class PlanetaryDownload : public QObject {
	Q_OBJECT
	QML_ELEMENT
	QML_UNCREATABLE("Session-owned")
	Q_PROPERTY(bool running READ running NOTIFY changed)
	Q_PROPERTY(double progress READ progress NOTIFY changed)
	Q_PROPERTY(QString message READ message NOTIFY changed)
	Q_PROPERTY(int activeVersion READ activeVersion NOTIFY changed)
	Q_PROPERTY(int targetVersion READ targetVersion NOTIFY changed)
	Q_PROPERTY(int selectedVersion READ selectedVersion WRITE setSelectedVersion NOTIFY changed)
	Q_PROPERTY(bool localAvailable READ localAvailable NOTIFY changed)
	Q_PROPERTY(bool selectedAvailable READ selectedAvailable NOTIFY changed)
	Q_PROPERTY(bool selectedRemovable READ selectedRemovable NOTIFY changed)
	Q_PROPERTY(bool pending READ pending NOTIFY changed)

   public:
	struct VerificationProgress {
		qint64 completed;
		qint64 total;
	};

	using ProgressCallback = std::function<void(const VerificationProgress&)>;
	using CancelCallback = std::function<bool()>;
	explicit PlanetaryDownload(QObject* parent = nullptr);
	~PlanetaryDownload() override;
	static std::unique_ptr<DE440Source> createSource(const ProgressCallback& progress = {},
	                                                 const CancelCallback& cancelled = {});
	static int pendingVersion();
	static QString verifiedPendingPath();
	static QString startupMessage();

	bool running() const { return m_reply != nullptr || m_localRunning; }

	double progress() const;

	QString message() const { return m_message; }

	int activeVersion() const;
	int targetVersion() const;
	int selectedVersion() const;
	void setSelectedVersion(int version);
	bool localAvailable() const;
	bool selectedAvailable() const;
	bool selectedRemovable() const;
	bool pending() const;

	void refresh() { emit changed(); }

	Q_INVOKABLE void start();
	Q_INVOKABLE void useLocal();
	Q_INVOKABLE void applySelection();
	Q_INVOKABLE void removeSelected();
	Q_INVOKABLE void cancel();
	Q_INVOKABLE void discardPending();

   signals:
	void changed();
	void installed();

   private:
	struct LocalResult {
		QString sourcePath;
		QString error;
		qint64 size = 0;
		qint64 modified = 0;
		bool cancelled = false;
		bool verificationFailed = false;
	};

	void begin(bool local);
	void beginLocal(const QString& source);
	void finishLocal();
	bool markPending(const QString& path, qint64 size, qint64 modified);
	void consume();
	void finish();
	QNetworkAccessManager m_network;
	QFutureWatcher<LocalResult> m_localWatcher;
	QTimer m_localProgressTimer;
	std::atomic<qint64> m_localReceived{0};
	std::atomic_bool m_localCancel{false};
	QNetworkReply* m_reply = nullptr;
	std::unique_ptr<QSaveFile> m_file;
	QCryptographicHash m_hash{QCryptographicHash::Sha256};
	QString m_message;
	QString m_failure;
	QString m_downloadPath;
	QHash<QString, QDateTime> m_rejectedFiles;
	qint64 m_received = 0;
	qint64 m_expectedSize = 0;
	QByteArray m_expectedHash;
	int m_target = 0;
	int m_selectedVersion = 0;
	bool m_localRunning = false;
	bool m_cancelled = false;
	bool m_finishing = false;
	bool m_downloaded = false;
};
