#pragma once
#include "orbital_core/Exporter.h"
#include "orbital_core/Photometry.h"
#include <fstream>
#include <functional>
#include <limits>
#include <utility>

namespace orbital_core::export_detail {
	struct SolutionSnapshot {
		const std::filesystem::path staging;
		const std::filesystem::path destination;
		std::vector<std::filesystem::path> obsolete;
	};

	ExportReport saveBatch(const std::filesystem::path& destination,
	                       const std::function<void(SolutionSnapshot&, ExportReport&)>& write);

	// One set of projections and photometry per solution, including standalone exports.
	class ExportSession {
	   public:
		ExportSession(const ExportContext& context, const std::filesystem::path& directory, ExportReport& report,
		              std::shared_ptr<const OrbitProjections> projections = {})
		    : context(context), directory(directory), report(report), projections_(std::move(projections))
		{
		}

		const ExportContext& context;
		const std::filesystem::path& directory;
		ExportReport& report;

		[[nodiscard]] const OrbitProjections& projections();
		[[nodiscard]] const OrbitProjection& cartesian();
		[[nodiscard]] const OrbitProjection& classical();
		[[nodiscard]] const OrbitProjection& equinoctial();
		[[nodiscard]] const photometry::Solution& asteroid();
		[[nodiscard]] const photometry::CometSolution& comet();
		[[nodiscard]] std::optional<double> absoluteMagnitude();

	   private:
		std::shared_ptr<const OrbitProjections> projections_;
		std::optional<photometry::Solution> asteroid_;
		std::optional<photometry::CometSolution> comet_;
	};

	[[nodiscard]] std::string sanitizePathPart(std::string text);
	[[nodiscard]] std::ofstream openTextFile(const std::filesystem::path& file);
	[[nodiscard]] std::string readableNumber(double value);
	void writeSolutionSnapshot(const FitPipelineResult& result, SolutionSnapshot& snapshot, ExportReport& report);
	void writePlanetocentricReport(ExportSession& session, SolutionSnapshot& snapshot, const OrbitView* view);
	void writeCovarianceHeader(std::ostream& os, const FitResult& fit, bool available);
	void writeOefElements(ExportSession& session);
	void writeCartesianOef(ExportSession& session);
	void writeReadableElements(ExportSession& session);
	void writeReadableCartesian(ExportSession& session);
	void writeResiduals(ExportSession& session);

	struct NodalDistances {
		double ascendingAu{std::numeric_limits<double>::quiet_NaN()};
		double descendingAu{std::numeric_limits<double>::quiet_NaN()};
	};

	struct EarthOrbitUsefulData {
		double moidAu{std::numeric_limits<double>::quiet_NaN()};
		std::optional<NodalDistances> nodes{};
	};

	[[nodiscard]] std::optional<EarthOrbitUsefulData> earthOrbitUsefulData(const Orbit& orbit) noexcept;
	void writeReadableMatrix(std::ostream& os, const Eigen::MatrixXd& matrix, const std::vector<std::string>& names,
	                         const char* title);
	[[nodiscard]] std::optional<Eigen::MatrixXd> inverseCovariance(const Eigen::MatrixXd& cov, OrbitFileFormat format);

	template <class Matrix>
	[[nodiscard]] bool usableCovariance(const Matrix& matrix)
	{
		if (matrix.rows() <= 0 || matrix.cols() <= 0 || matrix.rows() != matrix.cols())
			return false;

		bool any = false;
		for (Eigen::Index r = 0; r < matrix.rows(); ++r) {
			for (Eigen::Index c = 0; c < matrix.cols(); ++c) {
				const double v = matrix(r, c);
				if (!std::isfinite(v))
					return false;
				any = any || v != 0.0;
			}
		}
		return any;
	}

}  // namespace orbital_core::export_detail
