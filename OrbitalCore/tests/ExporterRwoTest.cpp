#include <gtest/gtest.h>

#include "orbital_core/Constants.h"
#include "orbital_core/Types.h"
#include "orbital_core/Exporter.h"
#include "orbital_core/Photometry.h"
#include "orbital_core/DE440Source.h"
#include "orbital_core/ObservationSet.h"
#include "orbital_core/StateVectors.h"
#include "fit/FitObservations.h"
#include "obs/AstrometricResidual.h"
#include "obs/ObservatoryCatalog.h"

#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>

using namespace orbital_core;

namespace {
	struct RwoRow {
		double sigmaRa, sigmaDec, biasRa, biasDec, residualRa, residualDec;
		double chi;
		char forceRa, forceDec;
		std::string magnitude;
		double magSigma{0.0};
		std::optional<double> magResidual;
		int astSelected{0};
		int magSelected{0};
	};

	struct RwoFile {
		double rms = -1.0;
		std::vector<RwoRow> rows;
	};

	RwoFile readRwo(const std::filesystem::path& path)
	{
		std::ifstream file(path);
		if (!file)
			throw std::runtime_error("Missing RWO file");
		RwoFile result;
		for (std::string line; std::getline(file, line);) {
			if (line.starts_with("RMSast"))
				result.rms = std::stod(line.substr(line.find('=') + 1));
			if (!line.starts_with(" 2020VV"))
				continue;
			const auto start = line.find("2020 ");
			if (start == std::string::npos)
				throw std::runtime_error("Missing RWO date");
			std::istringstream row(line.substr(start));
			double ignored;
			for (int i = 0; i < 8; ++i)
				row >> ignored;
			RwoRow parsed{};
			row >> parsed.sigmaRa >> parsed.forceRa >> parsed.biasRa >> parsed.residualRa;
			for (int i = 0; i < 4; ++i)
				row >> ignored;
			row >> parsed.sigmaDec >> parsed.forceDec >> parsed.biasDec >> parsed.residualDec;
			if (!row)
				throw std::runtime_error("Malformed RWO astrometry");
			std::istringstream tail(line);
			std::vector<std::string> tokens;
			for (std::string token; tail >> token;)
				tokens.push_back(token);
			parsed.chi = std::stod(tokens.at(tokens.size() - 3));
			parsed.astSelected = std::stoi(tokens.at(tokens.size() - 2));
			parsed.magSelected = std::stoi(tokens.back());
			const auto mag = line.size() - 41;
			parsed.magnitude = line.substr(mag, 6);
			if (line.substr(mag + 7, 5).find_first_not_of(' ') != std::string::npos)
				parsed.magSigma = std::stod(line.substr(mag + 7, 5));
			if (line.substr(mag + 13, 6).find_first_not_of(' ') != std::string::npos)
				parsed.magResidual = std::stod(line.substr(mag + 13, 6));
			result.rows.push_back(parsed);
		}
		return result;
	}

	class ExporterRwoTest : public ::testing::Test {
	   protected:
		FitResult fit;
		std::vector<ObsNode> observations;
		std::filesystem::path root;
		bool ownsRoot = false;

		void SetUp() override
		{
			fit.orbit =
			    make_orbit_from_states_vectors(StateVectors(Vec3D(1.0, 0.1, 0.02), Vec3D(0.01, 0.9, 0.1)), 2459165.5);
			ASSERT_TRUE(fit.orbit);
			fit.fitEpochOrbit = fit.orbit;
			const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
			for (int attempt = 0; attempt < 100 && !ownsRoot; ++attempt) {
				root = std::filesystem::temp_directory_path() /
				       ("orbital_rwo_test_" + std::to_string(stamp) + "-" + std::to_string(attempt));
				ownsRoot = std::filesystem::create_directory(root);
			}
			ASSERT_TRUE(ownsRoot);
		}

		void TearDown() override
		{
			if (ownsRoot) {
				std::error_code error;
				std::filesystem::remove_all(root, error);
			}
		}

		Residual addObservation(const char* station, double sigma)
		{
			ObsNode observation;
			observation.JD = 2459165.5 + observations.size() * 0.001;
			observation.RA = 1.0;
			observation.DEC = 0.2;
			observation.obsCode = station;
			observation.note2 = 'C';
			observation.catalogCode = 'V';
			observation.hasObserverSigma = true;
			observation.rmsRaArcsec = sigma;
			observation.rmsDecArcsec = sigma;
			observations.push_back(observation);

			Residual row{};
			row.jd = observation.epochJdTdb();
			row.raObs = observation.RA;
			row.decObs = observation.DEC;
			row.obsCode = station;
			row.dRA_arcsec = sigma;
			row.dDEC_arcsec = -2.0 * sigma;
			row.total_arcsec = std::hypot(row.dRA_arcsec, row.dDEC_arcsec);
			obs::PreparedObservation prepared;
			prepared.sigmaRa = prepared.sigmaDec = sigma * Constants::ARCSEC_RAD;
			row.astrometricWeight = obs::residualWeightForReport(prepared, row.dRA_arcsec * Constants::ARCSEC_RAD,
			                                                     row.dDEC_arcsec * Constants::ARCSEC_RAD, true);
			return row;
		}

		std::filesystem::path saveResiduals(OrbitFileFormat format)
		{
			ExportContext context;
			context.format = format;
			context.objectName = "2020VV";
			context.fitResult = &fit;
			context.observations = observations;
			context.rootDirectory = root;
			const auto report = Exporter::save(context, {ExportProduct::Residuals});
			return report.files.at(0);
		}

		RwoFile save() { return readRwo(saveResiduals(OrbitFileFormat::Oef)); }
	};
}  // namespace

TEST_F(ExporterRwoTest, PreservesAllElevenEsaAssignmentsInsteadOfStationRules)
{
	const std::array<double, 11> sigmas{0.02, 0.02, 0.02, 0.08, 0.08, 0.08, 0.08, 0.07, 0.07, 0.08, 0.20};
	for (std::size_t i = 0; i < sigmas.size(); ++i)
		fit.residuals.add(addObservation((i < 3 || (i >= 7 && i < 10)) ? "309" : "G37", sigmas[i]));
	const auto result = save();
	ASSERT_EQ(result.rows.size(), sigmas.size());
	for (std::size_t i = 0; i < sigmas.size(); ++i) {
		EXPECT_DOUBLE_EQ(result.rows[i].sigmaRa, sigmas[i]);
		EXPECT_DOUBLE_EQ(result.rows[i].sigmaDec, sigmas[i]);
		EXPECT_EQ(result.rows[i].forceRa, 'F');
		EXPECT_NEAR(result.rows[i].chi, std::sqrt(5.0), 0.005);
	}
	EXPECT_NEAR(result.rms, std::sqrt(5.0 / 2.0), 5e-6);
}

TEST_F(ExporterRwoTest, RovingExportRequiresTerrestrialCoordinates)
{
	fit.residuals.add(addObservation("247", 0.8));
	observations.back().isSatellite = true;
	observations.back().note2 = 'V';
	EXPECT_THROW(save(), std::invalid_argument);
}

TEST_F(ExporterRwoTest, ExportsRovingPositionWithEastLongitude)
{
	fit.residuals.add(addObservation("247", 0.8));
	observations.back().note2 = 'V';
	observations.back().rovingObserver = obs::RovingObserver{-122.123456789, 48.6233, 506.0};
	std::ifstream file(saveResiduals(OrbitFileFormat::Oef));
	for (std::string line; std::getline(file, line);) {
		if (!line.starts_with(" 2020VV") || line.at(13) != 'v')
			continue;
		std::istringstream fields(line.substr(33));
		double longitude, latitude, height;
		std::string station;
		ASSERT_TRUE(fields >> longitude >> latitude >> height >> station);
		EXPECT_DOUBLE_EQ(longitude, 237.876543);
		EXPECT_DOUBLE_EQ(latitude, 48.6233);
		EXPECT_DOUBLE_EQ(height, 506.0);
		EXPECT_EQ(station, observations.front().obsCode);
		return;
	}
	FAIL() << "Missing roving position";
}

TEST_F(ExporterRwoTest, ReadableResidualsPreserveSelectionAndRejectedMeasurements)
{
	const auto selected = addObservation("703", 0.0002);
	const auto rejected = addObservation("G37", 0.08);
	auto last = addObservation("G37", 0.04);
	observations.back().JD = observations[1].JD;
	last.jd = rejected.jd;
	fit.residuals.add(selected);
	fit.residuals.add(last);
	fit.allResiduals.add(selected);
	fit.allResiduals.add(rejected);
	fit.allResiduals.add(last);
	fit.keptObsIndices = {0, 2};
	const auto result = readRwo(saveResiduals(OrbitFileFormat::Readable));
	ASSERT_EQ(result.rows.size(), 3u);
	EXPECT_EQ(result.rows[0].astSelected, 1);
	EXPECT_DOUBLE_EQ(result.rows[0].residualRa, selected.dRA_arcsec);
	EXPECT_DOUBLE_EQ(result.rows[0].residualDec, selected.dDEC_arcsec);
	EXPECT_EQ(result.rows[1].astSelected, 0);
	EXPECT_DOUBLE_EQ(result.rows[1].residualRa, rejected.dRA_arcsec);
	EXPECT_DOUBLE_EQ(result.rows[1].residualDec, rejected.dDEC_arcsec);
	EXPECT_DOUBLE_EQ(result.rows[1].sigmaRa, 0.08);
	EXPECT_EQ(result.rows[2].astSelected, 1);
	EXPECT_DOUBLE_EQ(result.rows[2].residualRa, last.dRA_arcsec);
	EXPECT_DOUBLE_EQ(result.rows[2].sigmaRa, 0.04);
}

TEST_F(ExporterRwoTest, RejectsMismatchedSelectionEvenWithCompleteDiagnostics)
{
	const auto first = addObservation("703", 0.2);
	const auto second = addObservation("F51", 0.5);
	fit.allResiduals.add(first);
	fit.allResiduals.add(second);
	fit.residuals.add(first);
	fit.keptObsIndices = {0, 1};
	EXPECT_THROW(saveResiduals(OrbitFileFormat::Readable), std::invalid_argument);

	fit.residuals.add(second);
	fit.keptObsIndices = {0};
	EXPECT_THROW(saveResiduals(OrbitFileFormat::Oef), std::invalid_argument);
}

TEST_F(ExporterRwoTest, ReadableDatesPreserveObservationPrecision)
{
	const std::array<double, 3> seconds = {18534.096, 18534.123456, 86399.99};
	const Vec3D positionKm(-5634.1734, 2466.2657, -3038.3924);
	for (std::size_t i = 0; i < seconds.size(); ++i) {
		auto residual = addObservation(i == 1 ? "C51" : "703", 0.5);
		auto& obs = observations.back();
		obs.isSatellite = i == 1;
		if (obs.isSatellite)
			obs.satelliteOffsetEclAu = Convertors::ecvToEcl(positionKm / 149597870.7, Constants::EARTH_INCL);
		obs.hasSplitUtc = true;
		obs.utcMjdDay = i == 2 ? 59153 : 59139;
		obs.utcSecondsOfDay = seconds[i];
		obs.JD = 2400000.5 + obs.utcMjdDay + seconds[i] / 86400.0;
		obs.timeScale = time::Scale::UTC;
		obs.timeAccuracyDays = i == 2 ? 1e-6 : 1e-6 / 86400.0;
		obs.hasTimeAccuracy = i == 2;
		residual.jd = obs.epochJdTdb();
		fit.residuals.add(residual);
	}
	std::ifstream file(saveResiduals(OrbitFileFormat::Readable));
	std::size_t i = 0;
	std::size_t accuracyColumn = std::string::npos;
	for (std::string line; std::getline(file, line);) {
		if (!line.starts_with(" 2020VV"))
			continue;
		ASSERT_LT(i, seconds.size());
		const auto dateStart = line.find("2020 ");
		ASSERT_NE(dateStart, std::string::npos);
		std::istringstream row(line.substr(dateStart));
		int year = 0, month = 0;
		double day = 0.0, accuracy = 0.0;
		row >> year >> month >> day;
		ASSERT_TRUE(row);
		const auto dateLength = static_cast<std::size_t>(row.tellg());
		row >> accuracy;
		ASSERT_TRUE(row);
		EXPECT_EQ(year, 2020);
		EXPECT_NEAR(accuracy, observations[i].timeAccuracyDays, observations[i].timeAccuracyDays * 0.001);
		if (i < 2) {
			EXPECT_EQ(month, 10);
			EXPECT_NEAR((day - 17.0) * 86400.0, seconds[i], 0.0000005);
		} else {
			EXPECT_EQ(month, 11);
			EXPECT_DOUBLE_EQ(day, 1.0);
		}
		const auto column = line.find_first_not_of(' ', dateStart + dateLength);
		if (accuracyColumn == std::string::npos)
			accuracyColumn = column;
		EXPECT_EQ(column, accuracyColumn);
		if (observations[i].isSatellite) {
			std::string continuation;
			ASSERT_TRUE(std::getline(file, continuation));
			EXPECT_EQ(continuation.substr(dateStart, dateLength), line.substr(dateStart, dateLength));
			std::istringstream fields(continuation.substr(dateStart + dateLength));
			int unit;
			double x, y, z;
			std::string station;
			ASSERT_TRUE(fields >> unit >> x >> y >> z >> station);
			EXPECT_EQ(unit, 1);
			EXPECT_NEAR(x, positionKm.x, 1e-9);
			EXPECT_NEAR(y, positionKm.y, 1e-9);
			EXPECT_NEAR(z, positionKm.z, 1e-9);
			EXPECT_EQ(station, observations[i].obsCode);
		}
		++i;
	}
	EXPECT_EQ(i, seconds.size());
}

TEST_F(ExporterRwoTest, ReadableExportRetainsRadarObservation)
{
	ObsNode radar;
	radar.JD = 2459165.6;
	radar.obsCode = "251";
	radar.radar.emplace();
	radar.radar->transmitter = "253";
	radar.radar->frequencyHz = 8.56e9;
	radar.radar->delaySeconds = obs::RadarMeasurement{123.456789123456, 2e-6};
	observations.push_back(radar);
	Residual residual{};
	residual.radar.emplace();
	residual.radar->delaySeconds = Residual::RadarChannel{123.456789123456, 123.4, 0.056789123456, 2e-6};
	fit.residuals.add(residual);
	fit.keptObsIndices = {0};
	std::ifstream lines(saveResiduals(OrbitFileFormat::Readable));
	for (std::string line; std::getline(lines, line);) {
		if (!line.starts_with(" 2020VV"))
			continue;
		std::istringstream fields(line.substr(39));
		double range, accuracy, sigma, bias, residualKm;
		char forced;
		std::string transmitter, receiver;
		ASSERT_TRUE(fields >> range >> accuracy >> sigma >> forced >> bias >> residualKm >> transmitter >> receiver);
		constexpr double kmPerSecond = 299792.458 / 2;
		EXPECT_NEAR(range, radar.radar->delaySeconds->value * kmPerSecond, 5.1e-6);
		EXPECT_NEAR(sigma, radar.radar->delaySeconds->sigma * kmPerSecond, 5.1e-6);
		EXPECT_NEAR(residualKm, residual.radar->delaySeconds->residual * kmPerSecond, 5.1e-6);
		EXPECT_EQ(transmitter, radar.radar->transmitter);
		EXPECT_EQ(receiver, radar.obsCode);
		return;
	}
	FAIL() << "Missing radar measurement";
}

TEST_F(ExporterRwoTest, RadarAliasesResolveToOneCanonicalCatalogRecord)
{
	const auto& stations = obs::radarObservatoryCatalog();
	std::ifstream source(getExecutableDir() / "RADCODE.dat");
	ASSERT_TRUE(source);
	const auto parsed = obs::readRadarCatalog(source);
	for (const auto& [alias, canonical] : parsed.aliases) {
		SCOPED_TRACE(alias);
		EXPECT_EQ(&obs::radarObservatory(alias), &stations.at(canonical));
		EXPECT_FALSE(stations.contains(alias));
	}
	EXPECT_EQ(&obs::radarObservatory("251"), &stations.at("251"));
	EXPECT_THROW((void)obs::radarObservatory("-999"), std::invalid_argument);
	EXPECT_DOUBLE_EQ(obs::observatoryCatalog().at("273").cosPhi, 0.0);
	EXPECT_GT(obs::radarObservatory("273").cosPhi, 0.0);
}

TEST_F(ExporterRwoTest, VersionedRadarCatalogDerivesIdentifiersFromStationRows)
{
	std::istringstream input(
	    "! RADCODE format=2\r\n"
	    "Q01 -101 Z01 123.5 123456.789 -234567.891 Test station\r\n"
	    "Q02 - Q02 42 200000 100000 No JPL identifier\n"
	    "Q03 - - 43 300000 -200000 No alternative identifiers\n"
	    "Q04 -102 - 44 200000 100000 No MPC identifier\n");
	const auto parsed = obs::readRadarCatalog(input);
	ASSERT_EQ(parsed.stations.size(), 4u);
	ASSERT_EQ(parsed.aliases.size(), 3u);
	EXPECT_EQ(parsed.aliases.at("-101"), "Q01");
	EXPECT_EQ(parsed.aliases.at("Z01"), "Q01");
	EXPECT_EQ(parsed.aliases.at("-102"), "Q04");
	EXPECT_FALSE(parsed.aliases.contains("-"));
	const auto& record = parsed.stations.at("Q01");
	EXPECT_EQ(record.name, "Test station");
	EXPECT_DOUBLE_EQ(record.longitude, 123.5);
	EXPECT_DOUBLE_EQ(record.cosPhi, 123456.789 * (1e-10 / Constants::EARTH_RADIUS_IN_AU));
	EXPECT_DOUBLE_EQ(record.sinPhi, -234567.891 * (1e-10 / Constants::EARTH_RADIUS_IN_AU));
}

TEST_F(ExporterRwoTest, VersionedRadarCatalogRejectsAmbiguousOrMalformedData)
{
	const std::string header = "! RADCODE format=2\n";
	const std::string valid = "Q01 -101 Z01 123 200000 100000 Station\n";
	for (const auto& text :
	     std::vector<std::string>{"",
	                              valid,
	                              "! RADCODE format=1\n" + valid,
	                              header,
	                              header + header + valid,
	                              header + valid + valid,
	                              header + "! ALIAS -1 Q01\n" + valid,
	                              header + valid + "Q02 -101 Z02 42 200000 100000 Duplicate JPL\n",
	                              header + valid + "Q02 -102 Z01 42 200000 100000 Duplicate MPC\n",
	                              header + valid + "Z01 -102 Z02 42 200000 100000 Canonical collision\n",
	                              header + valid + "Q02 -102 Q01 42 200000 100000 MPC collision\n",
	                              header + "Q1 -101 Z01 123 200000 100000 Invalid key\n",
	                              header + "Q01 101 Z01 123 200000 100000 Invalid JPL\n",
	                              header + "Q01 -0101 Z01 123 200000 100000 Invalid JPL\n",
	                              header + "Q01 -0 Z01 123 200000 100000 Invalid JPL\n",
	                              header + "Q01 -101 Z1 123 200000 100000 Invalid MPC\n",
	                              header + "Q01 -101 Z01 360 200000 100000 Longitude\n",
	                              header + "Q01 -101 Z01 -1 200000 100000 Longitude\n",
	                              header + "Q01 -101 Z01 123 -200000 100000 RhoXY\n",
	                              header + "Q01 -101 Z01 123 0 0 Origin\n",
	                              header + "Q01 -101 Z01 nan 200000 100000 Nonfinite\n",
	                              header + "Q01 -101 Z01 123 inf 100000 Nonfinite\n",
	                              header + "Q01 -101 Z01 123 200000 1e999 Overflow\n",
	                              header + "Q01 -101 Z01 123 200000 100000suffix\n",
	                              header + "Q01 -101 Z01 123 200000 100000\n",
	                              header + "Q01 123 200000 100000 Legacy row\n"}) {
		SCOPED_TRACE(text);
		std::istringstream input(text);
		EXPECT_THROW((void)obs::readRadarCatalog(input), std::runtime_error);
	}
}

TEST_F(ExporterRwoTest, RadarCoordinatesRetainJplPrecisionAndLegacyStations)
{
	const auto& arecibo = obs::radarObservatory("-1");
	const auto& goldstone = obs::radarObservatory("-14");
	EXPECT_DOUBLE_EQ(arecibo.longitude, 293.2473068);
	EXPECT_DOUBLE_EQ(arecibo.cosPhi, 404849.131831505 * (1e-10 / Constants::EARTH_RADIUS_IN_AU));
	EXPECT_DOUBLE_EQ(arecibo.sinPhi, 133339.192641330 * (1e-10 / Constants::EARTH_RADIUS_IN_AU));
	EXPECT_DOUBLE_EQ(goldstone.longitude, 243.1104618);
	EXPECT_DOUBLE_EQ(goldstone.cosPhi, 347865.711081849 * (1e-10 / Constants::EARTH_RADIUS_IN_AU));
	EXPECT_DOUBLE_EQ(goldstone.sinPhi, 245795.765861793 * (1e-10 / Constants::EARTH_RADIUS_IN_AU));
	for (const auto* code : {"257", "274", "275", "276"})
		EXPECT_TRUE(obs::radarObservatoryCatalog().contains(code));
	EXPECT_THROW((void)obs::radarObservatory("-"), std::invalid_argument);
}

TEST_F(ExporterRwoTest, RadarLoadingAndPreparationUseRadarNamespaceForBothStations)
{
	struct RestoreEphemeris {
		IEphemerisSource* previous{getDefaultEphemerisSource()};

		~RestoreEphemeris() { setDefaultEphemerisSource(previous); }
	} restore;

	DE440Source ephemeris;
	ASSERT_TRUE(ephemeris.isAvailable());
	setDefaultEphemerisSource(&ephemeris);
	const auto path = root / "stations.xml";
	{
		std::ofstream file(path);
		file << "<ades version=\"2022\">";
		for (int day : {1, 2, 3})
			file << "<optical><permID>99942</permID><stn>500</stn><mode>CCD</mode>"
			     << "<obsTime>2020-01-0" << day << "T00:00:00Z</obsTime><ra>30</ra><dec>10</dec></optical>";
		for (const auto* receiver : {"259", "273", "316", "317"})
			file << "<radar><permID>99942</permID><trx>263</trx><rcv>" << receiver << "</rcv>"
			     << "<obsTime>2020-01-04T00:00:00Z</obsTime><com>1</com><frq>8560</frq>"
			     << "<delay>100</delay><rmsDelay>1</rmsDelay></radar>";
		file << "</ades>";
	}
	const auto loaded = loadObservations(path);
	ASSERT_EQ(loaded.all.size(), 7u);
	ASSERT_EQ(loaded.iod.size(), 3u);
	std::vector<ObsNode> radar;
	for (const auto& record : loaded.all) {
		if (!record.radar)
			continue;
		EXPECT_EQ(record.radar->transmitter, "035");
		EXPECT_EQ(record.obsName, obs::radarObservatory(record.obsCode).name);
		EXPECT_DOUBLE_EQ(record.cosPhi, obs::radarObservatory(record.obsCode).cosPhi);
		radar.push_back(record);
	}
	ASSERT_EQ(radar.size(), 4u);
	const auto prepared = fit::prepareFitObservations(radar, OrbitOptimizerConfig{});
	ASSERT_EQ(prepared.size(), radar.size());
	for (std::size_t i = 0; i < radar.size(); ++i) {
		EXPECT_EQ(prepared[i].observer.obsCode, radar[i].obsCode);
		EXPECT_EQ(prepared[i].transmitter.obsCode, "035");
		EXPECT_DOUBLE_EQ(prepared[i].observer.cosPhi, radar[i].cosPhi);
		EXPECT_DOUBLE_EQ(prepared[i].transmitter.cosPhi, obs::radarObservatory("-35").cosPhi);
		EXPECT_GT(prepared[i].observerOffsetEclAu.magnitude(), 0.0);
	}
}

TEST_F(ExporterRwoTest, PhotometryPreservesAdesBandSigmaAndFullPrecisionH)
{
	for (const auto mag : {21.614, 19.1}) {
		auto row = addObservation("T12", 0.2);
		const bool ades = observations.size() == 1;
		auto& obs = observations.back();
		obs.MAG = row.mag = mag;
		obs.magBand = row.magBand = ades ? 'G' : 'V';
		obs.magString = ades ? "21.614" : "19.1";
		obs.rmsMag = ades ? 0.087 : 0.0;
		row.magSigma = photometry::resolveSigma(obs.magString, obs.rmsMag);
		row.helioDistAu = row.geoDistAu = 1.0;
		fit.residuals.add(row);
	}
	const auto result = save();
	ASSERT_EQ(result.rows.size(), 2u);
	EXPECT_EQ(result.rows[0].magnitude, "21.61G");
	EXPECT_EQ(result.rows[1].magnitude, "19.1 V");
	EXPECT_DOUBLE_EQ(result.rows[0].magSigma, 0.09);
	EXPECT_DOUBLE_EQ(result.rows[1].magSigma, 0.7);
	const auto solution = photometry::fit(fit.residuals.data());
	ASSERT_TRUE(solution.absoluteMagnitude);
	for (std::size_t i = 0; i < result.rows.size(); ++i) {
		const auto expected = photometry::evaluate(fit.residuals.data()[i], solution);
		ASSERT_TRUE(result.rows[i].magResidual);
		ASSERT_TRUE(expected.residual);
		EXPECT_NEAR(*result.rows[i].magResidual, *expected.residual, 0.0051);
	}

	ExportContext context;
	context.format = OrbitFileFormat::Oef;
	context.objectName = "2020VV";
	context.fitResult = &fit;
	context.observations = observations;
	context.rootDirectory = root;
	const auto report = Exporter::save(context, {ExportProduct::OrbitElements});
	std::ifstream oef(report.directory / "orbit_equinoctial_oef.txt");
	bool found = false;
	for (std::string line; std::getline(oef, line);) {
		if (line.starts_with(" MAG")) {
			EXPECT_NEAR(std::stod(line.substr(4)), *solution.absoluteMagnitude, 0.00051);
			found = true;
		}
	}
	EXPECT_TRUE(found);
}

TEST_F(ExporterRwoTest, CometResidualsUseCometLawAndDoNotClassifyUnknownMagnitudes)
{
	for (int i = 0; i < 3; ++i) {
		auto row = addObservation("309", 0.2);
		auto& obs = observations.back();
		row.helioDistAu = i == 1 ? 2.0 : 1.0;
		row.geoDistAu = 1.0;
		row.mag = obs.MAG = i == 2 ? 20.0 : 15.0 + 10.0 * std::log10(row.helioDistAu);
		row.magBand = obs.magBand = i == 2 ? 'V' : 'T';
		obs.magString = i == 1 ? "18.01" : i == 2 ? "20.0" : "15.0";
		row.magSigma = 0.5;
		if (i != 2)
			row.nuclearMagnitude = false;
		fit.residuals.add(row);
	}
	ExportContext context;
	context.format = OrbitFileFormat::Oef;
	context.objectName = "2020VV";
	context.fitResult = &fit;
	context.observations = observations;
	context.rootDirectory = root;
	context.cometPhotometry = true;
	const auto report = Exporter::save(context, {ExportProduct::Residuals});
	const auto result = readRwo(report.directory / "weighted_residuals_rwo.txt");
	ASSERT_EQ(result.rows.size(), 3u);
	ASSERT_TRUE(result.rows[0].magResidual);
	ASSERT_TRUE(result.rows[1].magResidual);
	EXPECT_NEAR(*result.rows[0].magResidual, 0.0, 0.0051);
	EXPECT_NEAR(*result.rows[1].magResidual, 0.0, 0.0051);
	EXPECT_FALSE(result.rows[2].magResidual);
}

TEST_F(ExporterRwoTest, AstrometricRejectionDoesNotDiscardPhotometryOrItsLeaveOneOutCheck)
{
	for (std::size_t i = 0; i < 6; ++i) {
		auto row = addObservation("309", 0.2);
		row.helioDistAu = row.geoDistAu = 1.0;
		row.magBand = observations.back().magBand = 'V';
		row.magSigma = 1.0;
		row.mag = observations.back().MAG = i < 5 ? 20.0 : 23.0;
		fit.allResiduals.add(row);
		if (i < 5) {
			fit.residuals.add(row);
			fit.keptObsIndices.push_back(i);
		}
	}
	const auto result = save();
	ASSERT_EQ(result.rows.size(), 6u);
	ASSERT_TRUE(result.rows[0].magResidual);
	ASSERT_TRUE(result.rows[5].magResidual);
	EXPECT_DOUBLE_EQ(*result.rows[0].magResidual, -0.5);
	EXPECT_DOUBLE_EQ(*result.rows[5].magResidual, 2.5);
	EXPECT_EQ(result.rows[0].astSelected, 1);
	EXPECT_EQ(result.rows[0].magSelected, 1);
	EXPECT_EQ(result.rows[5].astSelected, 0);
	EXPECT_EQ(result.rows[5].magSelected, 0);
}

TEST_F(ExporterRwoTest, AstrometricRejectionAloneDoesNotRejectValidMagnitude)
{
	for (std::size_t i = 0; i < 6; ++i) {
		auto row = addObservation("309", 0.2);
		row.helioDistAu = row.geoDistAu = 1.0;
		row.magBand = observations.back().magBand = 'V';
		row.magSigma = 1.0;
		row.mag = observations.back().MAG = i == 5 ? 20.2 : 20.0;
		fit.allResiduals.add(row);
		if (i < 5) {
			fit.residuals.add(row);
			fit.keptObsIndices.push_back(i);
		}
	}
	const auto result = save();
	ASSERT_EQ(result.rows.size(), 6u);
	EXPECT_EQ(result.rows[5].astSelected, 0);
	EXPECT_EQ(result.rows[5].magSelected, 1);
}

TEST_F(ExporterRwoTest, PhotometricFlagDoesNotRejectAstrometryOrChangeMean)
{
	for (std::size_t i = 0; i < 5; ++i) {
		auto row = addObservation("309", 0.2);
		row.helioDistAu = row.geoDistAu = 1.0;
		row.magBand = observations.back().magBand = 'V';
		row.magSigma = 0.7;
		row.mag = observations.back().MAG = i == 4 ? 25.0 : 20.0;
		fit.residuals.add(row);
	}
	const auto result = save();
	ASSERT_EQ(result.rows.size(), 5u);
	EXPECT_EQ(result.rows[4].astSelected, 1);
	EXPECT_EQ(result.rows[4].magSelected, 0);
	ASSERT_TRUE(result.rows[4].magResidual);
	EXPECT_DOUBLE_EQ(*result.rows[4].magResidual, 4.0);
}

TEST_F(ExporterRwoTest, CometPhotometryIncludesAstrometricallyRejectedMeasurements)
{
	for (std::size_t i = 0; i < 2; ++i) {
		auto row = addObservation("309", 0.2);
		row.helioDistAu = row.geoDistAu = 1.0;
		row.magBand = observations.back().magBand = 'T';
		row.nuclearMagnitude = false;
		row.magSigma = 1.0;
		row.mag = observations.back().MAG = i == 0 ? 15.0 : 17.0;
		observations.back().magString = i == 0 ? "15.0" : "17.0";
		fit.allResiduals.add(row);
		if (i == 0) {
			fit.residuals.add(row);
			fit.keptObsIndices.push_back(i);
		}
	}
	ExportContext context;
	context.format = OrbitFileFormat::Oef;
	context.objectName = "2020VV";
	context.fitResult = &fit;
	context.observations = observations;
	context.rootDirectory = root;
	context.cometPhotometry = true;
	const auto report = Exporter::save(context, {ExportProduct::Residuals});
	const auto result = readRwo(report.directory / "weighted_residuals_rwo.txt");
	ASSERT_EQ(result.rows.size(), 2u);
	ASSERT_TRUE(result.rows[0].magResidual);
	ASSERT_TRUE(result.rows[1].magResidual);
	EXPECT_NEAR(*result.rows[0].magResidual, -1.0, 0.0051);
	EXPECT_NEAR(*result.rows[1].magResidual, 1.0, 0.0051);
	EXPECT_EQ(result.rows[1].astSelected, 0);
	EXPECT_EQ(result.rows[1].magSelected, 1);
}

TEST_F(ExporterRwoTest, CometPhotometricOutliersRemainInTheirComponentMean)
{
	for (std::size_t i = 0; i < 10; ++i) {
		auto row = addObservation("309", 0.2);
		row.helioDistAu = row.geoDistAu = 1.0;
		row.nuclearMagnitude = i % 2 == 0;
		row.magBand = observations.back().magBand = *row.nuclearMagnitude ? 'N' : 'T';
		row.magSigma = 0.5;
		row.mag = observations.back().MAG = i == 8 ? 20.0 : (*row.nuclearMagnitude ? 16.0 : 12.0);
		fit.residuals.add(row);
	}
	ExportContext context;
	context.format = OrbitFileFormat::Oef;
	context.objectName = "2020VV";
	context.fitResult = &fit;
	context.observations = observations;
	context.rootDirectory = root;
	context.cometPhotometry = true;
	const auto report = Exporter::save(context, {ExportProduct::Residuals});
	const auto result = readRwo(report.directory / "weighted_residuals_rwo.txt");
	ASSERT_EQ(result.rows.size(), 10u);
	EXPECT_EQ(result.rows[8].astSelected, 1);
	EXPECT_EQ(result.rows[8].magSelected, 1);
	ASSERT_TRUE(result.rows[8].magResidual);
	EXPECT_NEAR(*result.rows[8].magResidual, 3.2, 0.0051);
	EXPECT_EQ(result.rows[9].magSelected, 1);
}

TEST_F(ExporterRwoTest, PrefersFinalSelectedMetricOverFullSetDiagnosticPass)
{
	auto selected = addObservation("309", 0.02);
	auto rejected = addObservation("G37", 0.08);
	auto diagnosticSelected = selected;
	diagnosticSelected.astrometricWeight->sigmaRaArcsec = 0.20;
	diagnosticSelected.astrometricWeight->sigmaDecArcsec = 0.20;
	diagnosticSelected.astrometricWeight->chiSquared = 100.0;
	rejected.astrometricWeight->chiSquared = 10000.0;
	fit.residuals.add(selected);
	fit.allResiduals.add(diagnosticSelected);
	fit.allResiduals.add(rejected);
	fit.keptObsIndices = {0};
	const auto result = save();
	ASSERT_EQ(result.rows.size(), 2u);
	EXPECT_DOUBLE_EQ(result.rows[0].sigmaRa, 0.02);
	EXPECT_DOUBLE_EQ(result.rows[1].sigmaRa, 0.08);
	EXPECT_NEAR(result.rms, std::sqrt(5.0 / 2.0), 5e-6);
}

TEST_F(ExporterRwoTest, DoesNotReapplyObserverSigmaOrReweightStoredMetric)
{
	auto row = addObservation("G37", 0.08);
	row.astrometricWeight = ResidualWeight{0.16, 0.24, 0.5, true, false, true};
	fit.residuals.add(row);
	const auto result = save();
	ASSERT_EQ(result.rows.size(), 1u);
	EXPECT_DOUBLE_EQ(result.rows[0].sigmaRa, 0.16);
	EXPECT_DOUBLE_EQ(result.rows[0].sigmaDec, 0.24);
	EXPECT_EQ(result.rows[0].forceRa, 'T');
	EXPECT_EQ(result.rows[0].forceDec, 'F');
	EXPECT_NEAR(result.rows[0].chi, std::sqrt(0.5), 0.005);
	EXPECT_DOUBLE_EQ(result.rms, 0.5);
}

TEST_F(ExporterRwoTest, ProjectsOnlyPrintedRaBiasToGreatCircle)
{
	fit.residuals.add(addObservation("309", 0.02));
	auto& observation = observations[0];
	observation.biasRaArcsec = 2.0;
	observation.biasDecArcsec = 0.3;
	observation.DEC = Constants::PI / 3.0 - 0.3 * Constants::ARCSEC_RAD;
	const auto result = save();
	ASSERT_EQ(result.rows.size(), 1u);
	EXPECT_DOUBLE_EQ(result.rows[0].biasRa, 1.0);
	EXPECT_DOUBLE_EQ(result.rows[0].biasDec, 0.3);
	EXPECT_DOUBLE_EQ(observation.biasRaArcsec, 2.0);
}

TEST_F(ExporterRwoTest, PostFitChiDoesNotReplaceMeasurementRmsOrSigmas)
{
	auto row = addObservation("309", 0.02);
	row.astrometricWeight->postFitChiSquared = 16.0;
	fit.residuals.add(row);
	const auto result = save();
	ASSERT_EQ(result.rows.size(), 1u);
	EXPECT_DOUBLE_EQ(result.rows[0].chi, 4.0);
	EXPECT_DOUBLE_EQ(result.rows[0].sigmaRa, 0.02);
	EXPECT_DOUBLE_EQ(result.rows[0].sigmaDec, 0.02);
	EXPECT_NEAR(result.rms, std::sqrt(5.0 / 2.0), 5e-6);
}

TEST_F(ExporterRwoTest, RefusesToInventMissingFitWeights)
{
	auto row = addObservation("309", 0.02);
	row.astrometricWeight.reset();
	fit.residuals.add(row);
	EXPECT_THROW((void)save(), std::runtime_error);
}

TEST_F(ExporterRwoTest, PreservesSmallSigmas)
{
	constexpr double sigma = 0.0000123456789;
	fit.residuals.add(addObservation("F51", sigma));
	const auto result = save();
	ASSERT_EQ(result.rows.size(), 1u);
	EXPECT_NEAR(result.rows.front().sigmaRa, sigma, 5e-8);
	EXPECT_NEAR(result.rows.front().sigmaDec, sigma, 5e-8);
}

TEST_F(ExporterRwoTest, RejectsInvalidSnapshotRatherThanFallingBackToRules)
{
	auto row = addObservation("309", 0.02);
	row.astrometricWeight->sigmaRaArcsec = 0.0;
	fit.residuals.add(row);
	EXPECT_THROW((void)save(), std::runtime_error);
}

TEST_F(ExporterRwoTest, EmptyEffectiveSelectionIsNotWrittenAsAllIncluded)
{
	fit.allResiduals.add(addObservation("F51", .2));
	const auto result = save();
	ASSERT_EQ(result.rows.size(), 1u);
	EXPECT_EQ(result.rows.front().astSelected, 0);
}

TEST_F(ExporterRwoTest, LongObjectNamesAndTinyPhotometricErrorsDoNotPreventSaving)
{
	auto row = addObservation("F51", .2);
	row.mag = observations.front().MAG = 18.0;
	observations.front().magString = "18.000";
	observations.front().rmsMag = row.magSigma = .0001;
	row.helioDistAu = row.geoDistAu = 1.0;
	fit.residuals.add(row);
	ExportContext context;
	context.format = OrbitFileFormat::Oef;
	context.objectName = "2I/Borisov";
	context.fitResult = &fit;
	context.observations = observations;
	context.rootDirectory = root;
	const auto exported = Exporter::save(context, {ExportProduct::Residuals});
	ASSERT_EQ(exported.files.size(), 1u);
	EXPECT_GT(std::filesystem::file_size(exported.files.front()), 0u);
}

TEST(ResidualWeightReport, PreservesCorrelatedTimingMetric)
{
	obs::PreparedObservation prepared;
	prepared.sigmaRa = 0.4 * Constants::ARCSEC_RAD;
	prepared.sigmaDec = 0.6 * Constants::ARCSEC_RAD;
	const double l00 = 0.5;
	const double l10 = 0.18 / l00;
	const double l11 = std::sqrt(0.52 - l10 * l10);
	const double arc = Constants::ARCSEC_RAD;
	const obs::AstrometricResidualTransform transform{1.0 / l00 / arc, 0.0, -l10 / (l00 * l11) / arc, 1.0 / l11 / arc,
	                                                  true};
	const auto result = obs::residualWeightForReport(prepared, 0.3 * arc, -0.2 * arc, true, transform);
	EXPECT_NEAR(result.sigmaRaArcsec, 0.5, 1e-14);
	EXPECT_NEAR(result.sigmaDecArcsec, std::sqrt(0.52), 1e-14);
	const double expected =
	    (0.52 * 0.3 * 0.3 + 2.0 * 0.18 * 0.3 * 0.2 + 0.25 * 0.2 * 0.2) / (0.25 * 0.52 - 0.18 * 0.18);
	EXPECT_NEAR(result.chiSquared, expected, 1e-14);
}

TEST(ResidualWeightReport, UnweightedModeIgnoresStationAndObserverSigmas)
{
	obs::PreparedObservation prepared;
	prepared.sigmaRa = prepared.sigmaDec = 0.02 * Constants::ARCSEC_RAD;
	prepared.forceWeightRa = prepared.forceWeightDec = true;
	const auto result =
	    obs::residualWeightForReport(prepared, 3.0 * Constants::ARCSEC_RAD, 4.0 * Constants::ARCSEC_RAD, false);
	EXPECT_DOUBLE_EQ(result.sigmaRaArcsec, 1.0);
	EXPECT_DOUBLE_EQ(result.sigmaDecArcsec, 1.0);
	EXPECT_NEAR(result.chiSquared, 25.0, 1e-14);
	EXPECT_FALSE(result.weighted);
	EXPECT_FALSE(result.forceWeightRa);
	EXPECT_FALSE(result.forceWeightDec);
}
