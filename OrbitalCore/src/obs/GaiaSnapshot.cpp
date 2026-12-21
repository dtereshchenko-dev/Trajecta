#include "GaiaSnapshot.h"
#include "orbital_core/obs/GaiaFpr.h"

#include <openssl/sha.h>
#include <array>
#include <charconv>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace orbital_core::obs {
	std::string snapshotDigest(std::string_view bytes)
	{
		std::array<unsigned char, SHA256_DIGEST_LENGTH> hash{};
		if (!SHA256(reinterpret_cast<const unsigned char*>(bytes.data()), bytes.size(), hash.data()))
			throw std::runtime_error("Cannot verify saved observations");
		std::ostringstream out;
		out << std::hex << std::setfill('0');
		for (auto byte : hash)
			out << std::setw(2) << static_cast<unsigned>(byte);
		return out.str();
	}

	namespace {
		struct GaiaSettings {
			std::string source, sourceHash, responseHash, radiusSource, radius;
		};

		// Only the scalar keys written by the solution snapshot, not general application settings.
		GaiaSettings readSettings(const std::filesystem::path& path)
		{
			GaiaSettings result;
			if (!std::filesystem::exists(path))
				return result;
			std::ifstream input(path);
			if (!input)
				throw std::runtime_error("Cannot open the solution settings");
			std::string section;
			for (std::string line; std::getline(input, line);) {
				if (line.ends_with('\r'))
					line.pop_back();
				if (line.starts_with('[')) {
					section = line;
					continue;
				}
				const auto pos = line.find('=');
				if (pos == std::string::npos)
					continue;
				const auto key = std::string_view(line).substr(0, pos);
				const auto value = line.substr(pos + 1);
				if (section == "[fit]" && key == "gaiaPhotocenterRadiusKm")
					result.radius = value;
				if (section != "[gaiaFpr]")
					continue;
				if (key == "source") {
					if (value.starts_with('"')) {
						std::istringstream quoted(value);
						if (!(quoted >> std::quoted(result.source)))
							throw std::runtime_error("Invalid saved Gaia FPR source");
					} else
						result.source = value;
					if (result.source.starts_with("@@"))
						result.source.erase(0, 1);
				} else if (key == "sourceSha256")
					result.sourceHash = value;
				else if (key == "responseSha256")
					result.responseHash = value;
				else if (key == "radiusSource")
					result.radiusSource = value;
			}
			if (input.bad())
				throw std::runtime_error("Cannot read the solution settings");
			return result;
		}

		template <class T>
		T parseNumber(std::string_view text)
		{
			T value{};
			const auto [end, error] = std::from_chars(text.data(), text.data() + text.size(), value);
			if (error != std::errc{} || end != text.data() + text.size())
				throw std::runtime_error("Invalid saved Gaia FPR radius metadata");
			return value;
		}
	}  // namespace

	bool ownsSavedGaiaResponse(const std::filesystem::path& directory)
	{
		const auto file = directory / gaiaResponseFile;
		if (!std::filesystem::is_regular_file(std::filesystem::symlink_status(file)))
			return false;
		try {
			const auto settings = readSettings(directory / solutionSettingsFile);
			return !settings.responseHash.empty() &&
			       settings.responseHash == snapshotDigest(readGaiaResponseFile(file));
		} catch (const std::runtime_error&) {
			// Leave files of unknown origin untouched.
			return false;
		}
	}

	void restoreGaiaSnapshot(ObservationSet& observations)
	{
		const auto directory = observations.source.parent_path();
		const auto settings = readSettings(directory / solutionSettingsFile);
		if (settings.source.empty() || std::filesystem::u8path(settings.source) != observations.source.filename())
			return;
		if (settings.sourceHash != snapshotDigest(*observations.sourceBytes))
			throw std::runtime_error("Source observations do not match the saved Gaia FPR solution");
		auto data = std::make_shared<const std::string>(readGaiaResponseFile(directory / gaiaResponseFile));
		if (settings.responseHash != snapshotDigest(*data))
			throw std::runtime_error("The saved Gaia FPR file does not match this solution");

		const int source = parseNumber<int>(settings.radiusSource);
		if (source < 0 || source > static_cast<int>(GaiaRadiusSource::None))
			throw std::runtime_error("Invalid saved Gaia FPR radius source");
		std::optional<double> radius;
		if (!settings.radius.empty()) {
			radius = parseNumber<double>(settings.radius);
			if (!std::isfinite(*radius) || *radius <= 0)
				throw std::runtime_error("Invalid saved Gaia FPR radius");
		}
		const auto rows = parseGaiaFprResponse(*data, observations.targetNaifId - 2000000);
		observations = withGaiaFprObservations(observations, rows, radius);
		observations.gaiaFprResponse = std::move(data);
		observations.gaiaRadiusSource = static_cast<GaiaRadiusSource>(source);
	}
}  // namespace orbital_core::obs
