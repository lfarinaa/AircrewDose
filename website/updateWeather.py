"""Writes website/site/data/weather.json, the recorded space weather that the web site version of the calculator uses.

The page always loads the whole file, so that not even the server of the web site learns the date of a flight. It holds, with all times in Coordinated Universal Time,
  - wHourly: the solar activity index, after the end of the daily table of PARMA in models.json,
    from the Oulu neutron monitor for the hours from wHourlyStart (MV), and wForecast, the mean of the last solar rotation,
  - kp: the Kp index in thirds (0 to 27) of every 3-hour interval from kpStart, one character each (the character '0' plus the value, '~' without data),
  - protonHours: for every hour from protonStart, 0 without satellite data, 1 quiet, 2 with solar protons,
  - kpForecast: the Kp index in the three-day forecast of NOAA [start of the first 3-hour interval, values or null], and stormChances, its chance (%) of a solar radiation storm by day,
  - spectra: the proton spectrum of each hour with solar protons [amplitude, spectral index, break rigidity (GV), index above the break or null].

  - failedSources: the sources that could not be read in this run.

An earlier file is extended: past hours of protons stay as they are, except for the last refreshedDays days. A source that cannot be read keeps its earlier values, and a later run
fills the gap. --full starts from nothing."""
import argparse
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from aircrewdose import spaceWeather as weather  # noqa: E402
from aircrewdose.calculator import backgroundDays  # noqa: E402
from aircrewdose.solarParticleDose import eventHours, hourlySpectra  # noqa: E402

dataFolder = Path(__file__).resolve().parent / "site" / "data"
firstYear = 1951           # first year of the daily activity table of PARMA
refreshedDays = 4          # Placeholder: days whose proton data are read again, because the archive appears with a delay
kpRefreshedDays = 100      # Placeholder: days whose Kp is read again; definitive values replace the first ones within about two months
hour = pd.Timedelta(hours=1)
unreadable = (weather.SpaceWeatherError, ValueError, KeyError)  # problems of a source: no answer, or an answer in another form


def readKp(start, end):
    """Kp from GFZ Potsdam between two times, in thirds as text (see the module description)."""
    answer = json.loads(weather.download(weather.kpAddress, {"start": f"{start:%Y-%m-%dT%H:%M:%SZ}", "end": f"{end:%Y-%m-%dT%H:%M:%SZ}", "index": "Kp"}))
    series = pd.Series(np.array(answer["Kp"], dtype=float), index=pd.to_datetime(answer["datetime"], utc=True))
    series = series.reindex(pd.date_range(start, series.index[-1], freq="3h"))
    return "".join("~" if np.isnan(value) or value < 0 else chr(48 + round(3 * value)) for value in series)


def kpText(previous, now):
    """The whole Kp record, extending that of the previous file."""
    start = pd.Timestamp(year=firstYear, month=1, day=1, tz="UTC")
    kept = ""
    if previous:
        keptCount = max(0, len(previous["kp"]) - 8 * kpRefreshedDays)
        kept, start = previous["kp"][:keptCount], start + pd.Timedelta(hours=3 * keptCount)
    if kept:
        return kept + readKp(start, now)
    middle = pd.Timestamp(year=1990, month=1, day=1, tz="UTC")  # two requests of moderate size
    return readKp(start, middle - pd.Timedelta(hours=3)) + readKp(middle, now)


def noaaForecast():
    """The present forecast of NOAA in the form of the file: kpForecast and stormChances."""
    forecast = weather.stormForecast()
    return [f"{forecast.kp.index[0]:%Y-%m-%dT%H:%M}", [None if np.isnan(value) else round(float(value), 2) for value in forecast.kp]], forecast.stormChances


def protonDays(days, now):
    """State and spectra of the hours of the given archive days: a dictionary from the hour to None (quiet) or the spectrum. Each day is judged as for a flight on it: against the
    background of the days before."""
    archive = weather.archivedProtons((days[0] - pd.Timedelta(days=backgroundDays)).to_pydatetime(), days[-1].to_pydatetime()).dropna()

    def assess(day):
        """Hours of one day."""
        table = archive[(archive.index >= day - pd.Timedelta(days=backgroundDays)) & (archive.index < day + pd.Timedelta(days=1))]
        return assessTable(table, table.index[table.index >= day], now)
    result = {}
    with ThreadPoolExecutor(4) as executor:
        for part in executor.map(assess, days):
            result.update(part)
    return result


def assessTable(table, hours, now):
    """State of the given hours of a proton table (see protonDays). Hours whose spectrum cannot be found are left out: they count as not assessed."""
    if not len(hours):
        return {}
    events = eventHours(table)
    states = {time: None for time in hours}
    during = [time for time in hours if time in events.index]
    if during:
        try:
            counts = weather.ouluCounts((events.index[0] - 25 * hour).to_pydatetime(), min(events.index[-1] + hour, now).to_pydatetime())
            spectra = hourlySpectra(events, counts, weather.ouluSurveyCountRate())
        except weather.SpaceWeatherError as problem:
            print(f"No spectra for {during[0]} to {during[-1]}: {problem}")
            return {time: state for time, state in states.items() if time not in during}
        states.update({time: spectra[time] for time in during})
    return states


def orEarlier(name, read, earlier, failedSources):
    """The result of the function read or, when its source cannot be read, the values of the earlier file; name is then added to failedSources. Without an earlier file the problem is raised."""
    try:
        return read()
    except unreadable as problem:
        if earlier is None:
            raise
        failedSources.append(name)
        print(f"::warning::{name} could not be read, so its earlier values stay: {problem}")
        return earlier


def protonRecord(previous, now, failedSources):
    """protonHours and spectra up to the last measurement. Hours that no source gives keep their earlier state. Sources that cannot be read are added to failedSources."""
    start = pd.Timestamp(weather.goesArchiveStart)
    states, spectra, firstDay, earlierHours, earlierSpectra = "", {}, start, "", {}
    if previous:
        earlierHours, earlierSpectra = previous["protonHours"], previous["spectra"]
        recordEnd = start + len(earlierHours) * hour
        firstDay = max(start, min(recordEnd.floor("D"), now.floor("D") - pd.Timedelta(days=refreshedDays)))  # an old record is extended from its end, without a gap
        states = previous["protonHours"][:int((firstDay - start) / hour)].ljust(int((firstDay - start) / hour), "0")
        spectra = {time: values for time, values in previous["spectra"].items() if pd.Timestamp(time, tz="UTC") < firstDay}
    assessed = orEarlier("GOES proton archive", lambda: protonDays(list(pd.date_range(firstDay, now.floor("D"), freq="D")), now), {} if previous else None, failedSources)
    live = orEarlier("Live GOES protons", lambda: weather.goesProtons().dropna(), pd.DataFrame(), failedSources)
    if len(live):
        assessed.update(assessTable(live, live.index[live.index > max(assessed, default=firstDay - hour)], now))
    lastHour = max(max(assessed, default=firstDay - hour), start + (len(earlierHours) - 1) * hour)
    for time in pd.date_range(firstDay, lastHour, freq="h"):
        position, name = int((time - start) / hour), f"{time:%Y-%m-%dT%H}"
        if time not in assessed and earlierHours[position:position + 1] in ("1", "2"):
            states += earlierHours[position]
            if name in earlierSpectra:
                spectra[name] = earlierSpectra[name]
            continue
        spectrum = assessed.get(time)
        states += "0" if time not in assessed else "1" if spectrum is None else "2"
        if spectrum is not None:
            upperBreak = None if spectrum.highIndex is None else spectrum.breakRigidity
            spectra[name] = [spectrum.amplitude, spectrum.spectralIndex, upperBreak, spectrum.highIndex]
    return states, spectra


def hourlyActivity(models, tableEnd, now):
    """Activity index (MV) of the hours after the table of PARMA, from the Oulu monitor over the 24 hours that end 12 hours later, or now, and the forecast."""
    def toWIndex(counts):
        """Index at which the model predicts the count rate (counts/s); the inverse of the curve in models.json."""
        curve = models["monitorCurve"]
        return round(float(np.interp(counts, curve["counts"][::-1], curve["wIndex"][::-1])), 2)
    start = tableEnd + pd.Timedelta(days=1)
    counts = weather.ouluCounts((min(start, now - pd.Timedelta(days=weather.solarRotation)) - pd.Timedelta(days=1)).to_pydatetime(), now.to_pydatetime())
    hourly = []
    for time in pd.date_range(start, now.floor("h"), freq="h"):
        window = counts[(counts.index >= time - 24 * hour) & (counts.index <= time + 12 * hour)].iloc[-24:]
        hourly.append(toWIndex(window.mean()) if len(window) else None)
    return f"{start:%Y-%m-%d}", hourly, toWIndex(counts[counts.index >= now - pd.Timedelta(days=weather.solarRotation)].mean())


def earlierActivity(previous, tableEnd):
    """The activity values of the earlier file, shifted to a table of PARMA that may end later, or None without a file."""
    if not previous:
        return None
    start = tableEnd + pd.Timedelta(days=1)
    return f"{start:%Y-%m-%d}", previous["wHourly"][max(0, int((start - pd.Timestamp(previous["wHourlyStart"], tz="UTC")) / hour)):], previous["wForecast"]


def main():
    """Builds or extends the file."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--full", action="store_true", help="start from nothing instead of extending the present file")
    outputFile = dataFolder / "weather.json"
    previous = json.loads(outputFile.read_text()) if outputFile.exists() and not parser.parse_args().full else None
    models = json.loads((dataFolder / "models.json").read_text())
    now = pd.Timestamp(datetime.now(timezone.utc))
    failedSources = []
    with ThreadPoolExecutor(4) as executor:
        tableEnd = pd.Timestamp(models["wDailyEnd"], tz="UTC")
        kp, protons, activity = (
            executor.submit(orEarlier, "Kp index", lambda: kpText(previous, now), previous and previous["kp"], failedSources), executor.submit(protonRecord, previous, now, failedSources),
            executor.submit(orEarlier, "Oulu neutron monitor", lambda: hourlyActivity(models, tableEnd, now), earlierActivity(previous, tableEnd), failedSources))
        earlierForecast = (previous["kpForecast"], previous["stormChances"]) if previous and "kpForecast" in previous else (None, {})
        forecast = executor.submit(orEarlier, "NOAA forecast", noaaForecast, earlierForecast, failedSources)
        protonHours, spectra = protons.result()
        kpForecast, stormChances = forecast.result()
        wHourlyStart, wHourly, wForecast = activity.result()
        record = {"updated": f"{now:%Y-%m-%dT%H:%M}", "kpStart": f"{firstYear}-01-01", "kp": kp.result(), "kpForecast": kpForecast, "stormChances": stormChances, "wHourlyStart": wHourlyStart, "wHourly": wHourly, "wForecast": wForecast,
                  "protonStart": f"{weather.goesArchiveStart:%Y-%m-%d}", "protonHours": protonHours, "spectra": spectra, "failedSources": failedSources}
    temporaryFile = outputFile.with_suffix(".new")
    temporaryFile.write_text(json.dumps(record, separators=(",", ":")))
    temporaryFile.replace(outputFile)
    print(f"weather.json: {outputFile.stat().st_size / 1e6:.2f} MB, {len(spectra)} hours with solar protons, {protonHours.count('0')} hours without satellite data, last hour "
          f"{pd.Timestamp(weather.goesArchiveStart) + (len(protonHours) - 1) * hour:%Y-%m-%d %H:%M}")


if __name__ == "__main__":
    main()
