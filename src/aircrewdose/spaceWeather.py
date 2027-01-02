"""Space weather for the time of a flight: solar activity from the Oulu neutron monitor, geomagnetic activity (Kp) from GFZ
Potsdam, solar protons from the GOES satellites, and the three-day forecast of NOAA."""
import re
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, replace
from datetime import datetime, timedelta, timezone
from functools import lru_cache
from io import BytesIO, StringIO
from threading import Lock
from time import sleep

import h5py
import numpy as np
import pandas as pd
import requests

from .galacticDose import galacticDoseRates
from .geomagnetism import readParmaGrid
from .paths import cacheFolder, parmaFolder

neutronMonitorAddress = "https://www.nmdb.eu/nest/draw_graph.php"  # Neutron Monitor Database (NMDB), non-commercial use
kpAddress = "https://kp.gfz.de/app/json/"  # GFZ Potsdam, CC BY 4.0 (Matzka et al. 2021, https://doi.org/10.1029/2020SW002641)
goesAddress = "https://services.swpc.noaa.gov/json/goes/primary/"  # United States National Oceanic and Atmospheric Administration
forecastAddress = "https://services.swpc.noaa.gov/products/"  # three-day forecast of the same agency
# Reprocessed GOES proton archive (SGPS level 2, 5-minute means), United States National Centers for Environmental Information
goesArchiveAddress = "https://data.ngdc.noaa.gov/platforms/solar-space-observing-satellites/goes/goes19/l2/data/sgps-l2-avg5m/"
goesArchiveStart = datetime(2025, 4, 7, tzinfo=timezone.utc)  # GOES-19 became the primary satellite, https://www.swpc.noaa.gov
requestHeaders = {"User-Agent": "Mozilla/5.0 (aircrewdose)"}  # NMDB refuses the default agent of the requests library
requestTimeout = 60  # s
retryWaits, longestWait = (3, 10, 30), 60  # Placeholder: seconds before a busy service is asked again, and the longest wait that is accepted

ouluLatitude, ouluLongitude = 65.05, 25.47  # degrees, https://cosmicrays.oulu.fi/
moistGroundGeometry = 0.15  # water fraction of the ground, the value the PARMA Readme.txt recommends when it is unknown
# Counts of the Oulu monitor (counts/s, corrected for pressure and efficiency) per hundred counts per hour of PARMA's monitor:
# median over the days of 1996 to 2023, computed by tools/deriveMonitorNormalisation.py. It converts one instrument's efficiency
# into the other's; no dose enters it.
ouluNormalisation = 0.0465355
solarRotation = 27  # days, synodic rotation period of the Sun, the averaging time for flights in the future


class SpaceWeatherError(RuntimeError):
    """A space weather source could not be read or has no data for the requested time."""


class MissingDayError(SpaceWeatherError):
    """The GOES archive has no file for a day."""


def request(address, parameters=None):
    """Downloads one address and returns the response of requests. A service that is busy (status 429 or 503) is asked again after the time it names, or
    after the times of retryWaits. Raises SpaceWeatherError when the address cannot be read."""
    try:
        for wait in (*retryWaits, None):
            response = requests.get(address, params=parameters, headers=requestHeaders, timeout=requestTimeout)
            if response.status_code not in (429, 503) or wait is None:
                break
            named = response.headers.get("Retry-After", "")
            sleep(min(int(named), longestWait) if named.isdigit() else wait)
        response.raise_for_status()
    except requests.RequestException as problem:
        raise SpaceWeatherError(f"Cannot read {address}: {problem}") from problem
    return response


def download(address, parameters=None):
    """Text of one address (see request)."""
    return request(address, parameters).text


def ouluCounts(start, end, resolution=60):
    """Count rates of the Oulu neutron monitor (pandas Series, counts/s, indexed by the start of each interval in Coordinated
    Universal Time) between two datetimes, averaged over resolution minutes. Periods that ended over 60 days ago are cached. Whole days are
    requested, so that the service does not learn the time of a flight."""
    requestedStart, requestedEnd = start, end
    start = start.replace(hour=0, minute=0, second=0, microsecond=0)
    end = min(end.replace(hour=0, minute=0, second=0, microsecond=0) + timedelta(days=1), max(datetime.now(timezone.utc), start + timedelta(hours=1)))
    settled = end < datetime.now(timezone.utc) - timedelta(days=60)  # after that the monthly validation of the station is done
    cacheFile = cacheFolder / f"oulu_{start:%Y%m%d%H}_{end:%Y%m%d%H}_{resolution}.txt"
    if settled and cacheFile.exists():
        text = cacheFile.read_text()
    else:
        parameters = {"wget": 1, "stations[]": "OULU", "tabchoice": "revori", "dtype": "corr_for_efficiency", "tresolution": resolution,
                      "force": 1, "yunits": 0, "output": "ascii", "date_choice": "bydate"}
        for prefix, time in (("start", start), ("end", end)):
            parameters.update({f"{prefix}_year": time.year, f"{prefix}_month": time.month, f"{prefix}_day": time.day,
                               f"{prefix}_hour": time.hour, f"{prefix}_min": 0})
        text = download(neutronMonitorAddress, parameters)
        if settled:
            cacheFolder.mkdir(exist_ok=True)
            cacheFile.write_text(text)
    rows = re.findall(r"^(\d{4}-\d\d-\d\d \d\d:\d\d:\d\d);\s*([\d.]+)\s*$", text, flags=re.MULTILINE)
    if not rows:
        raise SpaceWeatherError(f"The Oulu neutron monitor has no data between {start:%Y-%m-%d %H:%M} and {end:%Y-%m-%d %H:%M}")
    times, counts = zip(*rows)
    series = pd.Series(np.array(counts, dtype=float), index=pd.to_datetime(times, utc=True), name="counts")
    series = series[(series.index >= requestedStart) & (series.index <= requestedEnd)]
    if series.empty:
        raise SpaceWeatherError(f"The Oulu neutron monitor has no data between {requestedStart:%Y-%m-%d %H:%M} and {requestedEnd:%Y-%m-%d %H:%M}")
    return series


@lru_cache(maxsize=1)
def ouluSurveyCountRate():
    """Mean count rate (counts/s) of the Oulu monitor in the solar minimum of 1996-1997, when the modulation potential was 400 MV."""
    return float(ouluCounts(datetime(1996, 1, 1, tzinfo=timezone.utc), datetime(1998, 1, 1, tzinfo=timezone.utc), resolution=1440).mean())


@lru_cache(maxsize=1)
def monitorResponseCurve():
    """PARMA's prediction for the Oulu monitor: W-index values (MV) and the count rates at them (hundreds of counts per hour)."""
    wIndexValues = np.linspace(-100.0, 300.0, 81)  # MV; wider than the range of PARMA's daily table since 1951 (-79 to 244)
    ouluCutoff = readParmaGrid()[round(ouluLatitude) + 90, round(ouluLongitude)]
    countRates = galacticDoseRates(wIndexValues, ouluCutoff, 0.0, moistGroundGeometry)["monitorCountRate"].to_numpy()
    return wIndexValues, countRates


def wIndexFromCounts(ouluCountRate):
    """PARMA's solar activity index (MV) at which the model predicts the measured count rate of the Oulu monitor (counts/s)."""
    wIndexValues, countRates = monitorResponseCurve()
    modelCountRate = np.asarray(ouluCountRate, dtype=float) / ouluNormalisation
    if np.any(modelCountRate > countRates.max()) or np.any(modelCountRate < countRates.min()):
        raise SpaceWeatherError("The neutron monitor count rate is outside the range of the model")
    return np.interp(modelCountRate, countRates[::-1], wIndexValues[::-1])


@lru_cache(maxsize=1)
def dailyWIndexTable():
    """PARMA's own daily W-index (pandas Series, MV, indexed by date); days without data are left out.

    The table marks the days with a ground-level event, when solar particles add to the count rate of the monitors and make the index too
    low. On those days the index is at least the linear interpolation between the nearest unmarked days."""
    with open(parmaFolder / "input" / "FFPtable.day") as tableFile:
        firstYear, lastYear = map(int, tableFile.readline().split()[:2])
        rows = [line.split() for line in tableFile if line.strip()]
    dates, values, isMarked = [], [], []
    for row in rows:
        for year, text in zip(range(firstYear, lastYear + 1), row[2:]):
            value = float(text)
            if value > -99.0:  # -100 marks a day without data
                dates.append(f"{year}-{int(row[0]):02d}-{int(row[1]):02d}")
                isMarked.append(value > 1000.0)  # 10000 is added on days with a ground-level event
                values.append(value - 10000.0 if value > 1000.0 else value)
    table = pd.DataFrame({"wIndex": values, "isMarked": isMarked}, index=pd.to_datetime(dates, errors="coerce"))
    table = table[table.index.notna()].sort_index()
    interpolated = table["wIndex"].mask(table["isMarked"]).interpolate(method="time")
    return table["wIndex"].where(~table["isMarked"], np.fmax(table["wIndex"], interpolated))


@dataclass(frozen=True)
class SolarActivity:
    """Solar activity index wIndex (MV) of a flight, a sentence that names its source, and whether it is an estimate because the data are missing."""
    wIndex: float
    source: str
    isMissing: bool = False


def recentActivity(now, purpose):
    """Mean solar activity of the last solar rotation, from the Oulu neutron monitor or, when it cannot be read, from the end of PARMA's daily table. purpose is the last word of its source."""
    try:
        counts = ouluCounts(now - timedelta(days=solarRotation), now)
        return SolarActivity(float(wIndexFromCounts(counts.mean())), f"Oulu neutron monitor, mean of the last {solarRotation} days, taken as the {purpose}")
    except SpaceWeatherError:
        latest = dailyWIndexTable().iloc[-solarRotation:]
        return SolarActivity(float(latest.mean()), f"daily solar activity table of PARMA, mean of the {solarRotation} days until {latest.index[-1]:%Y-%m-%d}, taken as the {purpose}", True)


def solarActivity(flightTime):
    """Solar activity for a flight at the given time (Coordinated Universal Time): PARMA's own daily value where its table has one,
    else the Oulu neutron monitor over the 24 hours around the flight (a full day, to average out the daily variation), or, for
    flights later than the data and when the monitor cannot be read, the mean of the last solar rotation."""
    table = dailyWIndexTable()
    day = pd.Timestamp(flightTime.date())
    if day in table.index:
        return SolarActivity(float(table[day]), f"daily solar activity table of PARMA for {flightTime:%Y-%m-%d}")
    now = datetime.now(timezone.utc)
    if flightTime > now + timedelta(hours=1):
        return recentActivity(now, "forecast")
    try:
        counts = ouluCounts(flightTime - timedelta(hours=24), min(flightTime + timedelta(hours=12), now)).iloc[-24:]
    except SpaceWeatherError:
        if day < table.index[-1]:
            raise
        return replace(recentActivity(now, "estimate"), isMissing=True)
    return SolarActivity(float(wIndexFromCounts(counts.mean())), f"Oulu neutron monitor, {counts.index[0]:%Y-%m-%d %H:%M} to {counts.index[-1]:%Y-%m-%d %H:%M} UTC")


kpLock = Lock()  # so that flights computed side by side share one download


def monthlyKp(year, month):
    """Kp of one month (Series indexed by the start of the 3-hour intervals), from GFZ Potsdam. A whole month is requested, so that the
    service does not learn the time of a flight. Months that ended over 60 days ago are cached."""
    start = pd.Timestamp(year=year, month=month, day=1, tz="UTC")
    end = start + pd.DateOffset(months=1) - pd.Timedelta(hours=3)
    cacheFile = cacheFolder / f"kp_{year}{month:02d}.csv"
    with kpLock:
        if cacheFile.exists():
            table = pd.read_csv(cacheFile, index_col=0)["Kp"]
            table.index = pd.to_datetime(table.index, utc=True)
            return table
        text = download(kpAddress, {"start": f"{start:%Y-%m-%dT%H:%M:%SZ}", "end": f"{end:%Y-%m-%dT%H:%M:%SZ}", "index": "Kp"})
        answer = pd.read_json(StringIO(text), typ="series")
        series = pd.Series(np.array(answer.get("Kp", []), dtype=float), index=pd.to_datetime(answer.get("datetime", []), utc=True), name="Kp").sort_index()
        if end < pd.Timestamp.now(tz="UTC") - pd.Timedelta(days=60):
            cacheFolder.mkdir(exist_ok=True)
            series.to_csv(cacheFile)
        return series


def kpIndices(times):
    """Geomagnetic activity index Kp (0 to 9) at the given times (list of datetimes), from GFZ Potsdam. Times after the last value
    get not-a-number, so that a caller can tell a quiet field from an unknown one."""
    months = sorted({(time.year, time.month) for time in times if time <= datetime.now(timezone.utc)})
    monthTables = [table for table in (monthlyKp(*month) for month in months) if len(table)]
    if not monthTables:
        return np.full(len(times), np.nan)
    kpSeries = pd.concat(monthTables)
    requested = pd.DatetimeIndex(times)
    positions = kpSeries.index.searchsorted(requested, side="right") - 1
    kpValues = np.where(positions >= 0, kpSeries.to_numpy()[np.maximum(positions, 0)], np.nan)
    tooLate = requested >= kpSeries.index[-1] + pd.Timedelta(hours=3)  # Kp is a 3-hour index
    return np.where(tooLate, np.nan, kpValues)


@dataclass
class StormForecast:
    """NOAA's forecast of the next three days. kp holds the Kp index (Series, 0 to 9, indexed by the start of the 3-hour intervals in Coordinated Universal Time; it
    starts some days back with observed values), and stormChances the chance (%) of a solar radiation storm of level S1 or stronger on each day (dictionary from the date)."""
    kp: pd.Series
    stormChances: dict


def stormForecast():
    """The present StormForecast. The files are the same for every flight, so the service does not learn the time of a flight."""
    try:
        rows = pd.read_json(StringIO(download(forecastAddress + "noaa-planetary-k-index-forecast.json")), convert_dates=False)
        days = pd.read_json(StringIO(download(forecastAddress + "noaa-scales.json")), typ="series", convert_dates=False)
        kp = pd.Series(rows["kp"].to_numpy(dtype=float), index=pd.to_datetime(rows["time_tag"], utc=True)).sort_index()
        chances = {day["DateStamp"]: float(day["S"]["Prob"]) for day in days if day["S"]["Prob"] is not None}
    except (ValueError, KeyError, TypeError) as problem:
        raise SpaceWeatherError(f"The forecast of NOAA has an unknown form: {problem}") from problem
    return StormForecast(kp.resample("3h").first(), chances)


def forecastKpIndices(forecast, times):
    """Kp of a StormForecast at the given times (list of datetimes); not-a-number outside the forecast."""
    return forecast.kp.reindex(pd.DatetimeIndex(times).floor("3h")).to_numpy()


def goesProtons():
    """Solar proton measurements of the last 7 days from the primary GOES satellite, as hourly means (pandas DataFrame indexed by
    Coordinated Universal Time) with the columns
      - flux201: differential flux of 160 to 242 MeV protons (channel P9), protons per (cm² s sr MeV),
      - flux334: differential flux of 276 to 404 MeV protons (channel P10), same units,
      - integral500: flux of protons above 500 MeV, protons per (cm² s sr)."""
    differential = pd.read_json(StringIO(download(goesAddress + "differential-protons-7-day.json")))
    integral = pd.read_json(StringIO(download(goesAddress + "integral-protons-7-day.json")))
    perKiloelectronvolt = 1000.0  # converts a flux per keV to a flux per MeV
    channels = {"flux201": differential[differential["channel"] == "P9"].set_index("time_tag")["flux"] * perKiloelectronvolt,
                "flux334": differential[differential["channel"] == "P10"].set_index("time_tag")["flux"] * perKiloelectronvolt,
                "integral500": integral[integral["energy"] == ">=500 MeV"].set_index("time_tag")["flux"]}
    table = pd.DataFrame(channels)
    table.index = pd.to_datetime(table.index, utc=True)
    if table.dropna().empty:
        raise SpaceWeatherError("The GOES proton files hold no complete measurements")
    return table.resample("1h").mean()


def archivedProtonDay(day):
    """GOES-19 proton fluxes of one past day as hourly means, with the columns of goesProtons. The mean of the two telescopes, which look
    east and west, is taken. The archive appears after one day; the numbers are cached."""
    cacheFile = cacheFolder / f"goes19_{day:%Y%m%d}.csv"
    if cacheFile.exists():
        table = pd.read_csv(cacheFile, index_col=0)
        table.index = pd.to_datetime(table.index, utc=True)
        return table
    folder = f"{goesArchiveAddress}{day:%Y}/{day:%m}/"
    try:
        listing = archiveListing(folder)
    except SpaceWeatherError as problem:
        if getattr(getattr(problem.__cause__, "response", None), "status_code", None) != 404:
            raise
        listing = ""  # the folder of a month appears with its first file
    versions = re.findall(rf"sci_sgps-l2-avg5m_g19_d{day:%Y%m%d}_v[\d-]+\.nc", listing)
    if not versions:
        raise MissingDayError(f"The GOES archive has no protons for {day:%Y-%m-%d}")
    response = request(folder + max(versions))
    with h5py.File(BytesIO(response.content)) as archive:
        seconds = archive["time"][...]
        differential = np.where(archive["AvgDiffProtonFlux"][...] >= 0, archive["AvgDiffProtonFlux"][...], np.nan) * 1000.0  # per keV to per MeV
        integral = np.where(archive["AvgIntProtonFlux"][...] >= 0, archive["AvgIntProtonFlux"][...], np.nan)
    times = pd.Timestamp("2000-01-01 12:00", tz="UTC") + pd.to_timedelta(seconds, unit="s")
    channelP9, channelP10 = 11, 12  # positions of the channels in the files (P1, P2A, P2B, P3 to P7, P8A to P8C, P9, P10)
    table = pd.DataFrame({"flux201": differential[:, :, channelP9].mean(axis=1), "flux334": differential[:, :, channelP10].mean(axis=1),
                          "integral500": integral.mean(axis=1)}, index=times).resample("1h").mean()
    cacheFolder.mkdir(exist_ok=True)
    table.to_csv(cacheFile)
    return table


@lru_cache(maxsize=None)
def archiveListing(folder):
    """List of the files in one monthly folder of the GOES archive (text of the page)."""
    return download(folder)


def archivedProtons(start, end):
    """Hourly GOES-19 proton fluxes from the day of start to the day of end (columns as in goesProtons). Days without a file in the
    archive are left out; an archive that cannot be read raises SpaceWeatherError."""
    days = pd.date_range(start.date(), end.date(), freq="D")

    def readDay(day):
        """Fluxes of one day, or None when the archive has no file for it."""
        try:
            return archivedProtonDay(day)
        except MissingDayError:
            return None

    with ThreadPoolExecutor(3) as executor:  # few at a time, because the archive refuses many requests at once
        tables = [table for table in executor.map(readDay, days) if table is not None]
    if not tables:
        raise SpaceWeatherError(f"The GOES archive has no protons between {start:%Y-%m-%d} and {end:%Y-%m-%d}")
    return pd.concat(tables).sort_index()


# Years around the activity minima and maxima of solar cycles 23 to 25 (sunspot number, https://www.sidc.be/SILSO/), and two whole cycles
solarMinimumYears, solarMaximumYears, solarCycleYears = (2008, 2009, 2019, 2020), (2000, 2001, 2002, 2014, 2024, 2025), tuple(range(1997, 2020))


def meanWIndex(years):
    """Mean of PARMA's daily W-index (MV) over the days of the given years."""
    table = dailyWIndexTable()
    return float(table[table.index.year.isin(years)].mean())
