"""Tests of the flight path, geomagnetic, galactic and solar particle models. None needs the network."""
import sys
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import pytest
import requests

from aircrewdose import Pilot, assumedFlightPath, computeFlightDose, readFlightPath
from aircrewdose import geomagnetism, neutronMonitor, solarParticleDose, spaceWeather, webPage
from aircrewdose.airports import findAirport
from aircrewdose.flightPath import greatCircleDistance, interpolateGreatCircle
from aircrewdose.galacticDose import cockpitGeometry, galacticDoseRates
from aircrewdose.paths import parmaFolder, repositoryFolder

departureTime = datetime(2024, 3, 1, 10, tzinfo=timezone.utc)


def testParmaMatchesItsOwnSampleOutput():
    """The driver reproduces the effective doses shipped with PARMA (DoseOut/ERII-exp.ICRP116, conditions in W, Rc, depth and g)."""
    sample = np.loadtxt(parmaFolder / "DoseOut" / "ERII-exp.ICRP116", skiprows=3)
    atmosphere = np.loadtxt(parmaFolder / "input" / "AtomDepth.inp", skiprows=1, max_rows=75)
    altitudes = np.interp(np.log(sample[:, 2]), np.log(atmosphere[::-1, 1]), atmosphere[::-1, 0]) if atmosphere[0, 1] > atmosphere[-1, 1] \
        else np.interp(np.log(sample[:, 2]), np.log(atmosphere[:, 1]), atmosphere[:, 0])
    rates = galacticDoseRates(sample[:, 0], sample[:, 1], altitudes / 0.3048e-3, sample[:, 3])
    assert np.allclose(rates["effectiveDose"], sample[:, 38], rtol=0.01)


def testDoseRatePhysics():
    """The dose rate grows with altitude and falls with shielding and solar activity; an aircraft lowers only the neutron part."""
    rate = lambda *condition: galacticDoseRates(*condition).iloc[0]
    reference = rate(70.0, 2.0, 35000.0)
    assert rate(70.0, 2.0, 39000.0)["effectiveDose"] > reference["effectiveDose"]
    assert rate(70.0, 12.0, 35000.0)["effectiveDose"] < reference["effectiveDose"]
    assert rate(150.0, 2.0, 35000.0)["effectiveDose"] < reference["effectiveDose"]
    cockpit = rate(70.0, 2.0, 35000.0, cockpitGeometry(245.0))
    assert cockpit["neutrons"] < reference["neutrons"] and cockpit["protons"] == reference["protons"]


def testGreatCircle():
    """A quarter of the equator is a quarter of the circumference, its middle is at 45 degrees, and the date line is crossed the short way."""
    assert greatCircleDistance(0, 0, 0, 90) == pytest.approx(np.pi / 2 * 6371.0)
    latitude, longitude = interpolateGreatCircle(0, 0, 0, 90, np.array([0.5]))
    assert (latitude[0], longitude[0]) == (pytest.approx(0, abs=1e-9), pytest.approx(45))
    assert abs(interpolateGreatCircle(10, 170, 10, -170, np.array([0.5]))[1][0]) == pytest.approx(180)


@pytest.mark.parametrize("departure, arrival", [("MAD", "JFK"), ("LEMD", "LEBL"), ("AKL", "SCL")])
def testAssumedPath(departure, arrival):
    """Assumed paths start and end at the airports, last as long as asked, and have increasing times and sensible altitudes."""
    path = assumedFlightPath(departure, arrival, departureTime, duration=6.0)
    assert path.duration == pytest.approx(6.0) and np.all(np.diff(path.elapsedTime) > 0)
    assert path.altitude[0] < 6000 and path.altitude[-1] < 6000 and 30000 <= path.altitude.max() <= 41000


@pytest.mark.parametrize("code", ["XXX", "", "QQQQ"])
def testUnknownAirportIsRefused(code):
    """Codes that belong to no real airport raise an error."""
    with pytest.raises(ValueError, match="No airport"):
        findAirport(code)


def testShortFlightStaysLow():
    """A flight shorter than a full climb and descent does not reach the cruise level."""
    assert assumedFlightPath("LEMD", "LEBL", departureTime, duration=0.5).altitude.max() < 25000


def testReadPath(tmp_path):
    """A path file is read back; flight levels in place of feet and decreasing times are refused."""
    pathFile = tmp_path / "path.csv"
    pathFile.write_text("time,latitude,longitude,altitude\n2024-03-01T10:00,40,-3,0\n2024-03-01T11:00,45,-10,35000\n2024-03-01T12:00,50,-20,37000\n")
    assert readFlightPath(pathFile).duration == pytest.approx(2.0)
    pathFile.write_text("time,latitude,longitude,altitude\n2024-03-01T10:00,40,-3,0\n2024-03-01T11:00,45,-10,350\n")
    with pytest.raises(ValueError, match="feet"):
        readFlightPath(pathFile)
    pathFile.write_text("time,latitude,longitude,altitude\n2024-03-01T10:00,40,-3,0\n2024-03-01T09:00,45,-10,35000\n")
    with pytest.raises(ValueError, match="increase"):
        readFlightPath(pathFile)


def testCutoffRigidity():
    """Shielding is strong near the magnetic equator and absent at the poles, and a storm never raises it."""
    assert geomagnetism.quietCutoffRigidity(10.0, 100.0, 2026.5) > 15.0
    assert geomagnetism.quietCutoffRigidity(85.0, 0.0, 2026.5) < 0.2
    cutoffs = np.linspace(0, 17, 50)
    assert np.all(geomagnetism.stormCutoffRigidity(cutoffs, 7.0) <= cutoffs)
    assert np.array_equal(geomagnetism.stormCutoffRigidity(cutoffs, 3.0), cutoffs)
    olderGrid, newerGrid = geomagnetism.cutoffGrid(2014.9), geomagnetism.cutoffGrid(2015.0)
    assert np.median(np.abs(olderGrid - newerGrid)) < 0.5


def testWIndexInvertsTheMonitorModel():
    """The index derived from a predicted monitor count rate is the index the prediction was made for."""
    wIndexValues, countRates = spaceWeather.monitorResponseCurve()
    assert np.all(np.diff(countRates) < 0)
    assert spaceWeather.wIndexFromCounts(countRates[20:60] * spaceWeather.ouluNormalisation) == pytest.approx(wIndexValues[20:60])


def testSolarResponseAgainstAnimaire():
    """The solar dose reproduces the table in the AniMAIRE README (thirdParty source: github.com/ssc-maire/AniMAIRE-public): protons
    2.56 R^-3.41 per (cm² s sr GV) at 65 N, 25 E in December 2006. AniMAIRE traces directions; here the vertical cutoff is used."""
    spectrum = solarParticleDose.SolarProtonSpectrum(2.56, 3.41)
    cutoff = float(geomagnetism.quietCutoffRigidity(65.0, 25.0, 2015.0))
    publishedRates = {9.4488: 3.108676, 11.2776: 5.993970, 12.1920: 7.953998}  # km, µSv/h
    for altitudeKilometres, publishedRate in publishedRates.items():
        assert solarParticleDose.solarDoseRate(spectrum, cutoff, altitudeKilometres / 0.3048e-3) == pytest.approx(publishedRate, rel=0.05)


def testSpectrumFitRecoversASpectrum():
    """The fit returns the spectrum whose satellite fluxes it is given."""
    amplitude, spectralIndex = 3.0, 5.0
    differentialFlux = lambda energy: amplitude * solarParticleDose.rigidityOf(energy) ** -spectralIndex / solarParticleDose.fluxPerRigidity(1.0, energy)
    integralFlux = amplitude / (spectralIndex - 1) * solarParticleDose.rigidityOf(500.0) ** (1 - spectralIndex)
    fluxes = differentialFlux(solarParticleDose.channel201Energy), differentialFlux(solarParticleDose.channel334Energy)
    for integral in (integralFlux, 0.0):
        fitted = solarParticleDose.fitSpectrum(*fluxes, integral)
        assert (fitted.amplitude, fitted.spectralIndex) == (pytest.approx(amplitude, rel=1e-3), pytest.approx(spectralIndex, rel=1e-3))


def testEventDetection():
    """Noise gives no event; hours with a strong excess do."""
    generator = np.random.default_rng(1)
    hours = pd.date_range("2026-12-20", periods=168, freq="1h", tz="UTC")
    table = pd.DataFrame({"flux201": generator.normal(4e-4, 4e-5, 168), "flux334": generator.normal(1e-4, 1e-5, 168),
                          "integral500": generator.normal(0.2, 0.005, 168)}, index=hours)
    assert len(solarParticleDose.eventHours(table)) == 0
    table.iloc[100:104] += [0.1, 0.02, 0.5]
    assert list(solarParticleDose.hourlySpectra(solarParticleDose.eventHours(table))) == list(hours[100:104])


def testFlightDoseAndPilot():
    """The species add up to the total, and the sex factor only changes the separate estimate."""
    path = assumedFlightPath("MAD", "JFK", departureTime)
    dose = computeFlightDose(path, Pilot("female"), wIndex=80.0, kpIndex=1.0, useLiveProtons=False)
    assert sum(dose.speciesDoses.values()) == pytest.approx(dose.galacticDose)
    assert 10 < dose.effectiveDose < 60 and dose.personalDose == pytest.approx(dose.effectiveDose * 4.106 / 4.075)
    assert dose.solarDose is None
    with pytest.raises(ValueError):
        Pilot("unknown")


def testCoarseDosesMatchTheFullPath():
    """The comparison doses at solar minimum, average and maximum agree with the full calculation within 1 %."""
    path = assumedFlightPath("MAD", "JFK", departureTime)
    result = computeFlightDose(path, wIndex=spaceWeather.meanWIndex(spaceWeather.solarCycleYears), kpIndex=0.0, useLiveProtons=False)
    assert result.solarCycleDoses["average"] == pytest.approx(result.galacticDose, rel=0.01)
    assert result.solarCycleDoses["solarMinimum"] > result.solarCycleDoses["average"] > result.solarCycleDoses["solarMaximum"]


def testMonitorConstrainsTheSolarSpectrum():
    """A spectrum fitted to the satellite fluxes and a monitor increase gives both back, and a softer event gives a smaller increase."""
    measured = dict(flux334=0.0026, integral500=1.06, modulation=900.0)
    for increase in (0.05, 0.3):
        spectrum = solarParticleDose.fitSpectrumWithMonitor(monitorIncrease=increase, **measured)
        assert neutronMonitor.solarIncrease(spectrum, 900.0, solarParticleDose.ouluCutoffRigidity) == pytest.approx(increase, rel=1e-3)
        assert spectrum.integralFlux(spectrum.breakRigidity) == pytest.approx(1.06, rel=1e-6)
    assert neutronMonitor.galacticCountRate(400.0) > neutronMonitor.galacticCountRate(900.0) > neutronMonitor.galacticCountRate(900.0, 5.0)


def testPilotSize():
    """The reference body has no size correction, a heavier one a smaller dose, and incomplete or impossible sizes are refused."""
    assert Pilot("male", height=176, weight=73).sizeFactor[0] == pytest.approx(1.0)
    heavier = Pilot("male", height=176, weight=100)
    assert 0.9 < heavier.sizeFactor[0] < 1.0 and -0.02 < heavier.weightChangeEffect("fat", 5.0)[0] < 0
    for arguments in ({"height": 180.0}, {"height": 1.8, "weight": 80.0}):
        with pytest.raises(ValueError):
            Pilot("male", **arguments)
    with pytest.raises(ValueError, match="sex"):
        Pilot(height=180.0, weight=80.0)


def testGroundLevelEventDoesNotLowerTheActivity():
    """On 11 November 2025 solar particles raised the monitor counts; the activity index must not dip below its neighbours that day."""
    table = spaceWeather.dailyWIndexTable()
    assert table["2025-11-11"] >= min(table["2025-11-10"], table["2025-11-14"])


def testOutsideRequestsHideTheFlight(monkeypatch, tmp_path):
    """Space weather is asked for in whole days or months: two flights on one day, on different routes and hours, send the same requests."""
    monkeypatch.setattr(spaceWeather, "cacheFolder", tmp_path)

    def requestsOf(hour):
        sent = []

        def recordRequest(address, parameters=None):
            sent.append((address, tuple(sorted((parameters or {}).items()))))
            raise spaceWeather.SpaceWeatherError("offline")
        monkeypatch.setattr(spaceWeather, "download", recordRequest)
        moment = datetime(2024, 3, 5, hour, 17, tzinfo=timezone.utc)
        for call in (lambda: spaceWeather.kpIndices([moment]), lambda: spaceWeather.ouluCounts(moment, moment)):
            with pytest.raises(spaceWeather.SpaceWeatherError):
                call()
        return sent
    assert requestsOf(3) == requestsOf(19) and len(requestsOf(3)) == 2


def testPageStaysLocal():
    """The page loads nothing from elsewhere, and its policy forbids connections to other computers."""
    page = webPage.pageFile.read_text()
    assert "https://" not in page and "http://" not in page.replace("http://www.w3.org/2000/svg", "")
    assert "default-src 'none'" in webPage.securityPolicy and "connect-src 'self'" in webPage.securityPolicy


def testAircraftMenuMatchesTheManual():
    """Every aircraft type of the page has the mass of the manual's table: the mean of the maximum take-off and landing masses, to 1 t."""
    import re
    menu = sorted((name, int(mass)) for mass, name in re.findall(r'<option value="(\d+)">([^<]+)</option>', webPage.pageFile.read_text()))
    rows = re.findall(r"^\| ([^|]+) \| ([\d.]+) \| ([\d.]+) \| (\d+) \|$", (repositoryFolder / "docs" / "MANUAL.md").read_text(), re.MULTILINE)
    assert len(menu) > 20 and menu == sorted((name, int(mass)) for name, _, _, mass in rows)
    assert all(abs((float(takeOff) + float(landing)) / 2 - int(mass)) <= 0.5 for _, takeOff, landing, mass in rows)


def testProfileSplitsTheDoseByParticle():
    """The dose rates by particle add up to the galactic dose rate, and their integrals to the doses by particle."""
    dose = computeFlightDose(assumedFlightPath("MAD", "JFK", departureTime), wIndex=70.0, kpIndex=0.0, useLiveProtons=False, withComparisons=False)
    parts = dose.profile[[f"{name}DoseRate" for name in dose.speciesDoses]].sum(axis=1)
    assert np.allclose(parts, dose.profile["galacticDoseRate"]) and sum(dose.speciesDoses.values()) == pytest.approx(dose.galacticDose)


def testManualPageShowsFiguresAndLists():
    """The manual page shows its figures as pictures, and no line keeps the marks of the source text."""
    from aircrewdose.webPage import manualFigures, manualPage
    page = manualPage()
    assert manualFigures() and all(f'<img src="{figure}"' in page for figure in manualFigures())
    assert not any(mark in page for mark in ("&lt;p ", "&lt;img", "&lt;https", "<p>  - "))


def testEuradosReferenceFlights():
    """H*(10) of the 23 reference flights of EURADOS Report 2012-03, at solar minimum and maximum, against the median of its 11 codes: the mean ratio is within the scatter of the codes (9 %, one
    standard deviation) and every flight within their largest difference (30 % at 95 % confidence). Both limits are from section 4 of the report. studies/compareWithEurados.py draws the comparison."""
    sys.path.insert(0, str(repositoryFolder / "studies"))
    from compareWithEurados import codeLimit, codeScatter, compareReferenceFlights
    comparison = compareReferenceFlights(onlyCockpit=True, stepLength=10.0)
    ratio = comparison["cockpit"] / comparison["median"]
    assert len(comparison) == 46
    assert (ratio.groupby(comparison["condition"]).mean() - 1).abs().max() < codeScatter
    assert (ratio - 1).abs().max() < codeLimit


def testMissingSpaceWeatherGivesAnEstimateAndAWarning(monkeypatch):
    """A recent flight has a dose and a warning when no source answers, and holds the last proton measurement for at most a day."""
    from aircrewdose import calculator
    from aircrewdose.report import resultDictionary, resultText

    def refuse(*arguments):
        """A source that does not answer."""
        raise spaceWeather.SpaceWeatherError("no answer")
    for module, name in ((spaceWeather, "ouluCounts"), (calculator, "ouluCounts"), (calculator, "kpIndices"), (calculator, "goesProtons"), (calculator, "stormForecast")):
        monkeypatch.setattr(module, name, refuse)
    now = pd.Timestamp.now(tz="UTC").floor("1h")
    path = assumedFlightPath("MAD", "JFK", (now - pd.Timedelta(hours=20)).to_pydatetime())
    dose = computeFlightDose(path, withComparisons=False)
    assert dose.effectiveDose > 0 and dose.solarDose is None
    for text in ("mean of the last 27 days", "Kp is missing", "solar particles is not included", "try again tomorrow"):
        assert text in dose.warning
    assert resultDictionary(computeFlightDose(path, wIndex=70.0, kpIndex=1.0, useLiveProtons=False, withComparisons=False))["warning"] is None

    def protonsUntil(lastHour):
        """Quiet protons of the seven days before lastHour."""
        hours = pd.date_range(lastHour - pd.Timedelta(days=7), lastHour, freq="1h")
        return pd.DataFrame({name: 1e-4 * (1 + 0.1 * np.sin(np.arange(len(hours)))) for name in ("flux201", "flux334", "integral500")}, index=hours)
    for hoursAgo, solarDose, text in ((1, 0.0, None), (18, 0.0, "last measurement"), (60, None, "not included")):
        monkeypatch.setattr(calculator, "goesProtons", lambda: protonsUntil(now - pd.Timedelta(hours=hoursAgo)))
        dose = computeFlightDose(path, wIndex=70.0, kpIndex=1.0, withComparisons=False)
        assert dose.solarDose == solarDose and (dose.warning is None if text is None else text in dose.warning)


def testFutureFlightFollowsTheForecast(monkeypatch):
    """A future flight takes Kp and the chance of a solar storm from the forecast of NOAA. Without a forecast it has a warning, and beyond it a note."""
    from aircrewdose import calculator
    from aircrewdose.report import resultDictionary
    now = pd.Timestamp.now(tz="UTC").floor("3h")
    hours = pd.date_range(now - pd.Timedelta(days=7), now + pd.Timedelta(days=3), freq="3h")
    chances = {f"{day:%Y-%m-%d}": 30.0 for day in pd.date_range(now.floor("D"), periods=4)}
    monkeypatch.setattr(calculator, "stormForecast", lambda: spaceWeather.StormForecast(pd.Series(6.0, index=hours), chances))
    monkeypatch.setattr(calculator, "kpIndices", lambda times: np.full(len(times), np.nan))

    def doseIn(hoursAhead, kpIndex=None):
        """Dose of a flight that starts some hours from now."""
        return computeFlightDose(assumedFlightPath("MAD", "JFK", (now + pd.Timedelta(hours=hoursAhead)).to_pydatetime()), wIndex=70.0, kpIndex=kpIndex, withComparisons=False)
    storm, quiet = doseIn(30), doseIn(30, kpIndex=0.0)
    assert storm.kpIsForecast and not quiet.kpIsForecast and storm.warning is None and storm.solarDose is None
    assert storm.galacticDose > 1.01 * quiet.galacticDose and storm.galacticDose == pytest.approx(doseIn(30, kpIndex=6.0).galacticDose)
    assert set(storm.stormChances.values()) == {30.0} and resultDictionary(storm)["highestKp"] == 6.0
    later = doseIn(24 * 20)
    assert not later.kpIsForecast and later.stormChances is None and later.warning is None and any("quiet field" in note for note in later.notes)

    def refuse():
        """A forecast that cannot be read."""
        raise spaceWeather.SpaceWeatherError("no answer")
    monkeypatch.setattr(calculator, "stormForecast", refuse)
    assert "forecast of NOAA is missing" in doseIn(30).warning and doseIn(30).galacticDose == pytest.approx(quiet.galacticDose)


def testForecastFilesAreRead(monkeypatch):
    """The two files of NOAA give Kp at the right hours and the chances by day, and another form is refused as an unreadable source."""
    files = {"noaa-planetary-k-index-forecast.json": '[{"time_tag":"2027-01-02T21:00:00","kp":3.33,"observed":"estimated","noaa_scale":null},{"time_tag":"2027-01-03T00:00:00","kp":5.67,"observed":"predicted","noaa_scale":"G2"}]',
             "noaa-scales.json": '{"0":{"DateStamp":"2027-01-02","S":{"Scale":"0","Prob":null}},"1":{"DateStamp":"2027-01-02","S":{"Scale":null,"Prob":"1"}},"2":{"DateStamp":"2027-01-03","S":{"Scale":null,"Prob":"25"}}}'}
    monkeypatch.setattr(spaceWeather, "download", lambda address, parameters=None: files[address.rsplit("/", 1)[1]])
    forecast = spaceWeather.stormForecast()
    kp = spaceWeather.forecastKpIndices(forecast, [pd.Timestamp(time, tz="UTC").to_pydatetime() for time in ("2027-01-02T23:59", "2027-01-03T02:10", "2027-01-03T03:00")])
    assert np.allclose(kp, [3.33, 5.67, np.nan], equal_nan=True) and forecast.stormChances == {"2027-01-02": 1.0, "2027-01-03": 25.0}
    files["noaa-scales.json"] = '{"message":"moved"}'
    with pytest.raises(spaceWeather.SpaceWeatherError):
        spaceWeather.stormForecast()


def testNewMonthOfTheProtonArchive(monkeypatch, tmp_path):
    """A month without a folder (status 404) counts as days without data, and any other refusal as an unreadable source."""
    status = {"code": 404}

    def refuse(address, **options):
        """Answer of a server that has no such folder or refuses."""
        response = requests.Response()
        response.status_code, response.url = status["code"], address
        return response
    monkeypatch.setattr(spaceWeather, "cacheFolder", tmp_path)
    monkeypatch.setattr(spaceWeather.requests, "get", refuse)
    spaceWeather.archiveListing.cache_clear()
    with pytest.raises(spaceWeather.MissingDayError):
        spaceWeather.archivedProtonDay(datetime(2027, 1, 1, tzinfo=timezone.utc))
    status["code"] = 403
    with pytest.raises(spaceWeather.SpaceWeatherError) as refusal:
        spaceWeather.archivedProtonDay(datetime(2027, 1, 1, tzinfo=timezone.utc))
    assert not isinstance(refusal.value, spaceWeather.MissingDayError)
