"""Compares the web site version (website/, JavaScript) with the Python calculator. Skipped without the built data files or without mini-racer, the JavaScript engine."""
import json
import re
import sys
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import pytest

from aircrewdose import calculator as calculatorModule
from aircrewdose import Pilot, assumedFlightPath, computeFlightDose, readFlightPath
from aircrewdose.paths import repositoryFolder
from aircrewdose.report import resultDictionary
from aircrewdose.solarParticleDose import SolarProtonSpectrum, solarDoseRate
from aircrewdose.standardCodes import cariEngine

miniRacer = pytest.importorskip("py_mini_racer")
websiteFolder = repositoryFolder / "website"
dataFolder = websiteFolder / "site" / "data"
if not (dataFolder / "models.json").exists():
    pytest.skip("run website/buildModels.py first", allow_module_level=True)
now = datetime(2026, 2, 1, tzinfo=timezone.utc)
largestDifference = 0.01  # relative; the interpolation in the tables must stay far below the model uncertainty of 11 %


def recordedKp(time):
    """Kp of a time: the record inside the CARI-7A package, or 1 without the package or the value."""
    engine = cariEngine()
    value = engine.kp.lookup(time.year, time.month, time.day, time.hour)[0] if engine else None
    return 1.0 if value is None else float(value)


def testWeather():
    """Space weather for the tests: the recorded Kp, and made-up quiet protons with one hour of solar protons."""
    kpTimes = pd.date_range("1951-01-01", "2026-02-01", freq="3h", inclusive="left")
    protonHours = (datetime(2026, 2, 1) - datetime(2025, 4, 7)).days * 24
    eventHour = (datetime(2025, 11, 11, 15) - datetime(2025, 4, 7)).days * 24 + 15
    return {"updated": "2026-02-01T00:00", "kpStart": "1951-01-01", "kp": "".join(chr(48 + 3 * int(recordedKp(time))) for time in kpTimes), "wHourlyStart": "2026-11-13",
            "wHourly": [], "wForecast": 80.0, "protonStart": "2025-04-07", "protonHours": "1" * eventHour + "2" + "1" * (protonHours - eventHour - 1),
            "spectra": {"2025-11-11T15": [2.0, 4.0, 1.09, 6.0]}}


testWeather.__test__ = False


@pytest.fixture(scope="module")
def siteCalculator():
    """The calculation of the web site as a Python function of the form fields."""
    engine = miniRacer.MiniRacer()
    engine.eval((websiteFolder / "flightDose.js").read_text())
    tables = np.fromfile(dataFolder / "models.bin", dtype="<f4").astype(float).tolist()
    cutoffs = np.fromfile(dataFolder / "cutoffs.bin", dtype="<u2").tolist()
    engine.eval(f"const weather = {json.dumps(testWeather())}, calculator = createCalculator({(dataFolder / 'models.json').read_text()}, weather, "
                f"{(dataFolder / 'airports.json').read_text()}, new Float32Array({tables}), new Uint16Array({cutoffs}));")

    def compute(clock=now, protonHours=None, forecast=None, **fields):
        """Result for the form fields at the time clock, or the message of the problem as a string. protonHours replaces that of the space weather, and forecast holds kpForecast and stormChances."""
        engine.eval(f"weather.protonHours = {json.dumps(protonHours or testWeather()['protonHours'])}; Object.assign(weather, {json.dumps(forecast or dict(kpForecast=None, stormChances={}))})")
        return json.loads(engine.eval(f"(() => {{ try {{ return JSON.stringify(calculator({json.dumps(fields)}, {clock.timestamp() * 1000})); }} "
                                      "catch (problem) { return JSON.stringify(problem.message); } })()"))
    return compute


flights = [dict(departure="CDG", arrival="JFK", time="2025-06-03T13:00", sex="male", height="185", weight="95"),
           dict(departure="JFK", arrival="HKG", time="2025-11-11T01:00", mass="350"),
           dict(departure="GRU", arrival="JNB", time="2009-07-01T18:00", sex="female", height="160", weight="50", level="410"),
           dict(departure="MAD", arrival="BCN", time="1991-06-12T09:30", duration="1.2", mass="60"),
           dict(departure="SYD", arrival="SCL", time="2024-05-11T02:00"), dict(departure="LEMD", arrival="LEZL", time="2001-04-15T08:00", duration="0.5")]


@pytest.mark.parametrize("fields", flights, ids=lambda fields: f"{fields['departure']}-{fields['arrival']}")
def testSiteMatchesTheInstalledCalculator(siteCalculator, monkeypatch, fields):
    """Doses, comparisons over the solar cycle, particles and the personal estimate agree with the Python code."""
    number = lambda name: float(fields[name]) if name in fields else None
    path = assumedFlightPath(fields["departure"], fields["arrival"], datetime.fromisoformat(fields["time"]), number("duration"), number("level"))
    site = siteCalculator(**fields)
    monkeypatch.setattr(calculatorModule, "kpIndices", lambda times: np.array([recordedKp(time) for time in times]))
    dose = computeFlightDose(path, Pilot(fields.get("sex"), False, number("height"), number("weight")), number("mass") or 245.0, useLiveProtons=False)
    installed = resultDictionary(dose)
    if site["solarDose"]:  # the made-up solar protons are not in the installed calculation
        site["personalDose"], site["effectiveDose"] = None, site["galacticDose"]
    assert site["path"] == installed["path"] and site["highestKp"] == installed["highestKp"]
    for name in ("effectiveDose", "ambientDose", "personalDose", "solarActivityIndex"):
        assert site[name] == pytest.approx(installed[name], rel=largestDifference, abs=0.06), name
    for name in ("speciesDoses", "solarCycleDoses"):
        assert site[name] == pytest.approx(installed[name], rel=2 * largestDifference, abs=0.02), name
    assert np.allclose(site["profile"]["latitude"], path.latitude, atol=1e-6) and np.allclose(site["profile"]["altitude"], path.altitude, atol=1e-6)
    if installed["size"]:
        assert site["size"]["factor"] == pytest.approx(installed["size"]["factor"]) and site["size"]["factorUncertainty"] == pytest.approx(installed["size"]["factorUncertainty"])
        assert site["size"]["changes"]["fat"]["dose"] == pytest.approx(installed["size"]["changes"]["fat"]["dose"], rel=largestDifference)
    codes = {code["name"]: code for code in installed["standardCodes"]}
    assert [code["name"] for code in site["standardCodes"]] == list(codes)
    # CARI-7A takes its own Kp, hourly factors and, before 2015, its own cutoff grids, so it can differ somewhat more
    for code in site["standardCodes"]:
        limit = 0.04 if code["name"].startswith("CARI") else largestDifference
        for quantity in ("effectiveDose", "ambientDose"):
            assert code[quantity] == pytest.approx(codes[code["name"]][quantity], rel=limit, abs=0.03), (code["name"], quantity)


def testSolarParticlesMatch(siteCalculator, monkeypatch):
    """The solar dose rate in the hour with protons is that of the Python function for the same spectrum, and zero before."""
    result = siteCalculator(departure="LHR", arrival="JFK", time="2025-11-11T14:00")
    profile, spectrum = result["profile"], SolarProtonSpectrum(2.0, 4.0, 1.09, 6.0)
    path = assumedFlightPath("LHR", "JFK", datetime(2025, 11, 11, 14))
    monkeypatch.setattr(calculatorModule, "kpIndices", lambda times: np.array([recordedKp(time) for time in times]))
    dose = computeFlightDose(path, wIndex=80.0, useLiveProtons=False, withComparisons=False)
    for step in (35, 45):
        assert 1 <= profile["hours"][step] < 2
        assert profile["solarRate"][step] == pytest.approx(solarDoseRate(spectrum, dose.profile["cutoffRigidity"][step], path.altitude[step]), rel=0.005)
    assert profile["solarRate"][20] == 0 and result["solarDose"] > 0


def testFlownPathAndProblems(siteCalculator, tmp_path):
    """A path file gives the same points as the Python reader, and wrong input gives a message."""
    text = "time,latitude,longitude,altitude\n2025-06-03T10:00:00,40.5,-3.6,2000\n2025-06-03T10:30:00+00:00,42,-8,34000\n2025-06-03 14:00:00,45,-40,36000\n"
    (tmp_path / "path.csv").write_text(text.replace(" 14", "T14").replace("+00:00", ""))
    path = readFlightPath(tmp_path / "path.csv")
    result = siteCalculator(pathCsv=text)
    assert np.allclose(result["profile"]["longitude"], path.longitude, atol=1e-6) and np.allclose(result["profile"]["hours"], path.elapsedTime / 60)
    assert "No airport" in siteCalculator(departure="QQQ", arrival="JFK", time="2025-06-03T10:00")
    assert "need the sex" in siteCalculator(departure="MAD", arrival="JFK", time="2025-06-03T10:00", height="180", weight="80")
    assert "flight levels" in siteCalculator(pathCsv=text.replace("34000", "340").replace("36000", "360").replace("2000\n", "20\n"))
    future = siteCalculator(departure="MAD", arrival="JFK", time="2026-11-20T10:00")
    assert future["solarDose"] is None and "forecast" in future["solarActivitySource"]


def testMissingDataGiveAnEstimateAndAWarning(siteCalculator):
    """The record of the tests ends on 1 February 2026 at 00:00, and the daily activity on 12 November 2026."""
    route, day = dict(departure="MAD", arrival="JFK"), lambda *date: datetime(*date, tzinfo=timezone.utc)
    assert siteCalculator(**route, time="2026-01-30T10:00")["warning"] is None
    late = siteCalculator(clock=day(2026, 2, 2), **route, time="2026-02-01T02:00")
    assert "Kp is missing" in late["warning"] and "last measurement (2026-01-31 23:00 UTC)" in late["warning"] and "try again tomorrow" in late["warning"] and late["solarDose"] == 0
    later = siteCalculator(clock=day(2026, 2, 5), **route, time="2026-02-03T10:00")
    assert "solar particles is not included" in later["warning"] and later["solarDose"] is None and later["effectiveDose"] > 0
    noMonitor = siteCalculator(clock=day(2026, 11, 22), **route, time="2026-11-20T10:00")
    assert "mean of the last 27 days" in noMonitor["warning"] and noMonitor["solarActivityIndex"] == 80
    assert siteCalculator(clock=day(2026, 11, 18), **route, time="2026-11-20T10:00")["warning"] is None  # a future flight
    hours = testWeather()["protonHours"]
    oldGap = siteCalculator(**route, time="2025-06-03T10:00", protonHours="0" * 2000 + hours[2000:])
    assert oldGap["warning"] is None and oldGap["solarDose"] is None and any("missing during the flight" in note for note in oldGap["notes"])


def testFutureFlightFollowsTheForecast(siteCalculator):
    """Kp and the chance of a solar storm come from the forecast, with the same dose as in the installed version."""
    route = dict(departure="MAD", arrival="JFK")
    forecast = dict(kpForecast=["2026-01-31T00:00", [1.0] * 12 + [6.0] * 12], stormChances={"2026-02-02": 30.0})
    storm, quiet = (siteCalculator(**route, time="2026-02-02T10:00", forecast=used) for used in (forecast, None))
    assert storm["kpIsForecast"] and storm["highestKp"] == 6 and storm["stormChances"] == {"2026-02-02": 30.0} and storm["warning"] is None
    assert not quiet["kpIsForecast"] and quiet["stormChances"] is None and "forecast of NOAA is missing" in quiet["warning"]
    path = assumedFlightPath("MAD", "JFK", datetime(2026, 2, 2, 10))
    for result, kpIndex in ((storm, 6.0), (quiet, 0.0)):
        dose = computeFlightDose(path, wIndex=result["solarActivityIndex"], kpIndex=kpIndex, useLiveProtons=False, withComparisons=False)
        assert result["galacticDose"] == pytest.approx(dose.galacticDose, rel=largestDifference)
    past = siteCalculator(clock=datetime(2026, 2, 2, tzinfo=timezone.utc), **route, time="2026-02-01T04:00", forecast=forecast)
    assert "follows the forecast of NOAA" in past["warning"] and past["stormChances"] is None
    assert siteCalculator(**route, time="2026-02-20T10:00", forecast=forecast)["warning"] is None


def testUpdateKeepsEarlierDataOfFailedSources(monkeypatch):
    """Without the archive and the live files the proton record stays as it was, and a failed source is named; without an earlier record the update fails."""
    sys.path.insert(0, str(websiteFolder))
    import updateWeather

    def refuse(*arguments):
        """A source that does not answer."""
        raise updateWeather.weather.SpaceWeatherError("403")
    monkeypatch.setattr(updateWeather.weather, "archivedProtons", refuse)
    monkeypatch.setattr(updateWeather.weather, "goesProtons", refuse)
    earlier, failedSources = testWeather(), []
    earlier["protonHours"] = earlier["protonHours"][:-30] + "2" + "1" * 29
    lastEvent = pd.Timestamp("2026-02-01") - pd.Timedelta(hours=30)
    earlier["spectra"][f"{lastEvent:%Y-%m-%dT%H}"] = [1.0, 4.0, None, None]
    assert updateWeather.protonRecord(earlier, pd.Timestamp("2026-02-01T05:00", tz="UTC"), failedSources) == (earlier["protonHours"], earlier["spectra"])
    assert failedSources == ["GOES proton archive", "Live GOES protons"]
    with pytest.raises(updateWeather.weather.SpaceWeatherError):
        updateWeather.protonRecord(None, pd.Timestamp("2026-02-01", tz="UTC"), [])
    start, hourly, forecast = updateWeather.earlierActivity({"wHourlyStart": "2026-01-01", "wHourly": list(range(72)), "wForecast": 80.0}, pd.Timestamp("2026-01-01", tz="UTC"))
    assert (start, hourly[0], len(hourly), forecast) == ("2026-01-02", 24, 48, 80.0)


def testSiteContactsNobodyElse():
    """The scripts load only the files of the site, and the page forbids everything else."""
    sys.path.insert(0, str(websiteFolder))
    import buildSite
    scripts = (websiteFolder / "flightDose.js").read_text() + (websiteFolder / "loadCalculator.js").read_text()
    assert not re.search(r"https?://|XMLHttpRequest|sendBeacon|localStorage|cookie", scripts) and scripts.count("fetch(") == 1
    assert "default-src 'none'" in buildSite.policy and "connect-src 'self'" in buildSite.policy
