#include "ExportInternal.h"
#include <stdexcept>
#include <utility>

namespace orbital_core::export_detail {
	namespace fs = std::filesystem;

	// Reserve a private directory on the same volume. Never delete another run's backups.
	ExportReport saveBatch(const fs::path& destination,
	                       const std::function<void(SolutionSnapshot&, ExportReport&)>& write)
	{
		const auto pending = destination / ".export-pending";
		const auto backup = pending / "previous";
		SolutionSnapshot snapshot{pending / "new", destination, {}};
		ExportReport report{destination, {}};
		if (!fs::create_directory(pending))
			throw std::runtime_error("Export in progress or unfinished: " + pending.string());

		using Move = std::pair<fs::path, fs::path>;
		std::vector<Move> moves;
		std::size_t completed = 0;
		std::error_code cleanup;
		try {
			fs::create_directory(snapshot.staging);
			fs::create_directory(backup);
			write(snapshot, report);
			for (auto& file : report.files)
				file = destination / file.filename();

			// Plan every rename before touching the current solution. Other files and subdirectories stay put.
			const auto preserve = [&](const fs::path& name) {
				const auto target = destination / name;
				const auto status = fs::symlink_status(target);
				if (!fs::exists(status))
					return;
				if (!fs::is_regular_file(status))
					throw std::runtime_error("Refusing to replace non-file export target: " + target.string());
				moves.emplace_back(target, backup / name);
			};
			for (const auto& name : snapshot.obsolete) {
				if (name.empty() || name.has_parent_path() || name == "." || name == "..")
					throw std::invalid_argument("Invalid obsolete solution file name");
				preserve(name);
			}
			for (const auto& entry : fs::directory_iterator(snapshot.staging)) {
				if (!fs::is_regular_file(entry.symlink_status()))
					throw std::runtime_error("Expected a regular solution file");
				const auto name = entry.path().filename();
				preserve(name);
				moves.emplace_back(entry.path(), destination / name);
			}
			for (const auto& [from, to] : moves) {
				fs::rename(from, to);
				++completed;
			}
		} catch (...) {
			bool restored = true;
			while (completed) {
				const auto& [from, to] = moves[--completed];
				fs::rename(to, from, cleanup);
				if (cleanup)
					restored = false;
			}
			if (!restored)
				throw std::runtime_error("Could not restore every solution file. Recovery files: " + pending.string());
			fs::remove_all(pending, cleanup);
			throw;
		}
		fs::remove_all(pending, cleanup);
		return report;
	}
}  // namespace orbital_core::export_detail
