"""Compares this calculator and CARI-7A with doses measured in flight. Writes studies/measurements.csv, docs/figures/measurements.png and, next to the input, the results of
every flight and point. The input tables were transcribed from the references and are not part of the repository, for reasons of copyright (references/data/).

All values are ambient dose equivalents H*(10), the quantity that the instruments are calibrated for.
  - measuredFlights.csv: 64 flights of 1998 and 1999 with a tissue-equivalent proportional counter (key mccall2000, tables 3.1 and 3.2): month, airports, flight levels and the
    minutes at each. The routes are not given, so great circles are assumed. The statistical error is 18 % for 5 minutes (section 6.3 of
    the reference), so about 2 % for a flight of 5 hours. The doses include the correction of the calibration by 0.87; single calibration beams differ from it by up to 15 % (chapter 3).
  - measuredDoseRates.csv: dose rates at a cutoff rigidity and flight level. DLR 2007-2008 is table 1 of matthia2014, DLR 2015 is table 3 of mertens2016, REFLECT 2017 is table 3 of
    ambrozova2020 (three tissue-equivalent counters over the Czech Republic), and ICRU 84 is the reference data set of ICRU Report 84 as given in table 11 of copeland2017.
Nothing is adjusted to the measurements. The flights that reach at least 28 000 ft are the main set, because airliners cruise there; the others were flown by transport aircraft."""
import sys
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

studyFolder = Path(__file__).resolve().parent
sys.path.insert(0, str(studyFolder.parent / "src"))
from aircrewdose.airports import findAirport  # noqa: E402
from aircrewdose.calculator import integrateOverFlight  # noqa: E402
from aircrewdose.flightPath import FlightPath, interpolateGreatCircle, sampleWaypoints  # noqa: E402
from aircrewdose.galacticDose import cockpitGeometry, defaultAircraftMass, freeAirGeometry, galacticDoseRates  # noqa: E402
from aircrewdose.geomagnetism import quietCutoffRigidity  # noqa: E402
from aircrewdose.paths import parmaFolder  # noqa: E402
from aircrewdose.plotStyle import codeStyles, figureSettings  # noqa: E402
from aircrewdose.spaceWeather import dailyWIndexTable  # noqa: E402
from aircrewdose.standardCodes import cariEngine  # noqa: E402

inputFolder = studyFolder.parent / "references" / "data"
# Codes of the reference that differ from the airport table (its table D.1): Townsville, Darwin and Nadi; Nanisivik is closed (position from OurAirports)
otherCodes = {"BTL": "YBTL", "PDN": "YPDN", "NAD": "NFFN"}
nanisivik = (72.98, -84.61, 2106.0)  # degrees and feet
airlinerLevel = 280  # flight level that separates the main set from the low flights
lowTripMonth = "1999-08"  # month of the seven flights of one trip of a CC-130 between Canada, the Azores, Tenerife, Abidjan and Bangui
attenuationCoefficient = 0.0062  # cm²/g, fall of the measured dose rate with atmospheric depth between 31 000 and 39 000 ft (section 4.4 of mccall2000)
resamplings = 10000  # bootstrap samples for the uncertainties
codes = {"cockpit": "This calculator, in the cockpit", "outside": "This calculator, outside the aircraft", "cari": "CARI-7A, outside the aircraft"}


def position(code):
    """Latitude and longitude (degrees) and elevation (feet) of an airport of the reference."""
    if code == "YSR":
        return nanisivik
    airport = findAirport(otherCodes.get(code, code))
    return airport.latitude, airport.longitude, airport.elevation


def flightPath(flight):
    """Path (FlightPath) of a row of measuredFlights.csv: great circle, with 2 minutes for each change of level. The minutes at each level are scaled so that the total agrees with the duration."""
    departure, arrival = position(flight.departure), position(flight.arrival)
    levels, minutes = np.array(flight.levels.split("/"), float), np.array(flight.levelMinutes.split("/"), float)
    ends = flight.climb + np.cumsum(minutes) * (flight.duration - flight.climb - flight.descent) / minutes.sum()
    times, altitudes = [0.0, flight.climb], [departure[2], 100 * levels[0]]
    for end, level, nextLevel in zip(ends[:-1], levels[:-1], levels[1:]):
        times += [end - 1, end + 1]
        altitudes += [100 * level, 100 * nextLevel]
    times, altitudes = np.array(times + [ends[-1], flight.duration]), np.array(altitudes + [100 * levels[-1], arrival[2]])
    latitude, longitude = interpolateGreatCircle(*departure[:2], *arrival[:2], times / flight.duration)
    middle = datetime.fromisoformat(f"{flight.month}-15").replace(hour=12, tzinfo=timezone.utc)
    return sampleWaypoints(FlightPath(middle, times, latitude, longitude, altitudes, "", True), 4.0)


def cariRate(latitude, longitude, altitude, date, cutoffRigidity=None):
    """Ambient dose equivalent rate (µSv/h) of CARI-7A at a position (degrees) and altitude (feet) in a month; cutoffRigidity (GV) replaces that of the position."""
    engine = cariEngine()  # also makes the package importable
    from opencari.engine import Overrides
    return engine.dose_rate(latitude, longitude, alt_ft=max(altitude, 0.0), year=date.year, month=date.month, day=0, hour=0, quantity="H10", particle=0,
                            overrides=Overrides(rv=cutoffRigidity, kp=0.0)).value


def flightDoses():
    """The measured flights with the ambient dose equivalents (µSv) of the codes, at the mean solar activity of the month and in a quiet magnetic field."""
    activity, rows = dailyWIndexTable(), []
    for flight in pd.read_csv(inputFolder / "measuredFlights.csv").itertuples():
        path = flightPath(flight)
        date = path.departureTime
        cutoff, wIndex = quietCutoffRigidity(path.latitude, path.longitude, date.year + date.month / 12), activity.loc[flight.month].mean()
        rates = {name: galacticDoseRates(wIndex, cutoff, path.altitude, geometry)["ambientDose"] for name, geometry in (("cockpit", cockpitGeometry(defaultAircraftMass)), ("outside", freeAirGeometry))}
        rates["cari"] = [cariRate(float(latitude), float(longitude), float(altitude), date) for latitude, longitude, altitude in zip(path.latitude, path.longitude, path.altitude)]
        highest = max(map(float, flight.levels.split("/")))
        rows.append({"month": flight.month, "departure": flight.departure, "arrival": flight.arrival, "highestLevel": highest, "measured": flight.ambientDose,
                     **{name: integrateOverFlight(rate, path.elapsedTime) for name, rate in rates.items()}})
    return pd.DataFrame(rows)


def ratesFromHigherLevels(rates):
    """Average dose rates (µSv/h) at the cruising levels of the low flights of August 1999 that follow from measurements alone, next to the calculated ones. The rate measured at 33 000 ft in 2007 and 2008
    is taken at the cutoff rigidity of each point and scaled with exp(-μ (h - h33)), where
      - μ is attenuationCoefficient, the measured fall of the dose rate with atmospheric depth (cm²/g),
      - h and h33 are the atmospheric depths of the flight and of 33 000 ft (g/cm²).
    The Sun was more active in 1999, so the true rates are somewhat lower. The coefficient is extrapolated to lower levels than it was measured at."""
    atmosphere = np.loadtxt(parmaFolder / "input" / "AtomDepth.inp", skiprows=1, max_rows=75)[:, :2]  # altitude (km) and depth (g/cm²)
    atmosphere = atmosphere[np.argsort(atmosphere[:, 0])]
    depth = lambda altitude: np.exp(np.interp(np.asarray(altitude) * 0.3048e-3, atmosphere[:, 0], np.log(atmosphere[:, 1])))
    reference = rates[(rates.campaign == "DLR 2007-2008") & (rates.flightLevel == 330)].sort_values("cutoffRigidity")
    rows = []
    for flight in pd.read_csv(inputFolder / "measuredFlights.csv").query("month == @lowTripMonth").itertuples():
        path = flightPath(flight)
        cutoff = quietCutoffRigidity(path.latitude, path.longitude, 1999.6)
        rate = np.interp(cutoff, reference.cutoffRigidity, reference.measured) * np.exp(-attenuationCoefficient * (depth(path.altitude) - depth(33000.0)))
        rows.append({"departure": flight.departure, "arrival": flight.arrival, "meanCutoff": cutoff.mean(), "measured": flight.ambientDose, "fromHigherLevels": integrateOverFlight(rate, path.elapsedTime)})
    return pd.DataFrame(rows)


def doseRates():
    """The measured dose rates with the rates (µSv/h) of the codes, at the mean solar activity of the days of the measurement."""
    activity, rows = dailyWIndexTable(), []
    for point in pd.read_csv(inputFolder / "measuredDoseRates.csv").itertuples():
        start, end = pd.Timestamp(point.start), pd.Timestamp(point.end)
        latitude, longitude = (50.4, 15.8) if point.campaign.startswith("REFLECT") else (60.0, 0.0)  # degrees; only used where no cutoff is given
        cutoff = quietCutoffRigidity(np.array([latitude]), np.array([longitude]), start.year)[0] if np.isnan(point.cutoffRigidity) else point.cutoffRigidity
        mass = defaultAircraftMass if np.isnan(point.aircraftMass) else point.aircraftMass  # REFLECT: Placeholder, 20 t for a small business jet
        wIndex, altitude = activity.loc[start:end].mean(), 100.0 * point.flightLevel
        months = pd.date_range(start.replace(day=1), end, freq="3MS")
        rows.append({"campaign": point.campaign, "cutoffRigidity": cutoff, "flightLevel": point.flightLevel, "measured": point.ambientDoseRate, "uncertainty": point.uncertainty,
                     **{name: float(galacticDoseRates(wIndex, np.array([cutoff]), np.array([altitude]), geometry)["ambientDose"].iloc[0]) for name, geometry in (("cockpit", cockpitGeometry(mass)), ("outside", freeAirGeometry))},
                     "cari": np.mean([cariRate(latitude, longitude, altitude, month, float(cutoff)) for month in months])})
    return pd.DataFrame(rows)


def summarise(table, label):
    """Agreement of each code with the measurements of a table: a list of rows with the geometric mean of calculated over measured, its bootstrap standard uncertainty, the scatter around it
    (standard deviation of the logarithm), the root mean square of the logarithm of the ratio, which includes the bias, and the root mean square minus that of CARI-7A with its bootstrap uncertainty."""
    logRatios = np.log(table[list(codes)].to_numpy() / table[["measured"]].to_numpy())
    sample = np.random.default_rng(1).integers(0, len(table), (resamplings, len(table)))
    means, squares = logRatios[sample].mean(axis=1), np.sqrt((logRatios[sample] ** 2).mean(axis=1))
    rows = []
    for index, name in enumerate(codes):
        ratio = np.exp(logRatios[:, index].mean())
        rows.append({"data": label, "count": len(table), "code": name, "meanRatio": ratio, "uncertainty": ratio * means[:, index].std(), "scatter": logRatios[:, index].std(ddof=1),
                     "rootMeanSquare": np.sqrt((logRatios[:, index] ** 2).mean()), "minusCari": np.sqrt((logRatios[:, index] ** 2).mean()) - np.sqrt((logRatios[:, 2] ** 2).mean()),
                     "minusCariUncertainty": (squares[:, index] - squares[:, 2]).std()})
    return rows


def drawFigure(flights, rates):
    """Calculated over measured doses of the airliner flights, and measured and calculated dose rates of the German flights against the cutoff rigidity."""
    plt.rcParams.update(figureSettings)
    figure, (flightAxis, rateAxis) = plt.subplots(1, 2, figsize=(12.5, 4.8), layout="constrained")
    main = flights[flights.highestLevel >= airlinerLevel]
    for name in ("cockpit", "cari"):
        flightAxis.plot(main.measured, main[name] / main.measured, linestyle="none", label=codes[name], **{key: codeStyles[name][key] for key in ("color", "marker", "fillstyle")}, markersize=7, markeredgewidth=1.6)
    flightAxis.axhline(1, color="0.4", linewidth=1.2)
    flightAxis.set(xlabel="Measured ambient dose equivalent of the flight (µSv)", ylabel="Calculated / measured", xscale="log", yscale="log", ylim=(0.5, 2.6))
    flightAxis.set_yticks([0.5, 0.7, 1, 1.4, 2], ["0.5", "0.7", "1", "1.4", "2"])
    flightAxis.set_yticks([], minor=True)
    flightAxis.set_xticks([5, 10, 20, 50], ["5", "10", "20", "50"])
    flightAxis.legend(loc="upper right")
    german = rates[rates.campaign == "DLR 2007-2008"]
    for level, shade in ((380, 1.0), (330, 0.45)):
        points = german[german.flightLevel == level].sort_values("cutoffRigidity")
        rateAxis.errorbar(points.cutoffRigidity, points.measured, points.uncertainty, color="black", alpha=shade, marker="o", linestyle="none", capsize=3, label=f"Measured, {level // 10} 000 ft")
        for name in ("cockpit", "cari"):
            rateAxis.plot(points.cutoffRigidity, points[name], color=codeStyles[name]["color"], linestyle=codeStyles[name]["linestyle"], linewidth=2.8, alpha=max(shade, 0.6), label=codes[name] if level == 380 else None)
    rateAxis.set(xlabel="Cutoff rigidity (GV)", ylabel="Ambient dose equivalent rate (µSv/h)", ylim=(0, None))
    rateAxis.legend()
    figure.savefig(studyFolder.parent / "docs" / "figures" / "measurements.png")


if __name__ == "__main__":
    with ProcessPoolExecutor(2) as executor:
        flightJob, rateJob = executor.submit(flightDoses), executor.submit(doseRates)
        flights, rates = flightJob.result(), rateJob.result()
    flights.round(3).to_csv(inputFolder / "comparedFlights.csv", index=False)
    rates.round(3).to_csv(inputFolder / "comparedDoseRates.csv", index=False)
    isMain, isGerman = flights.highestLevel >= airlinerLevel, rates.campaign == "DLR 2007-2008"
    summary = pd.DataFrame(summarise(flights[isMain], "flights, airliner levels") + summarise(flights[~isMain & (flights.month == lowTripMonth)], "flights, low, August 1999") + summarise(flights[~isMain & (flights.month != lowTripMonth)], "flights, low, other months") + summarise(rates[isGerman], "DLR 2007-2008"))
    summary.round(3).to_csv(studyFolder / "measurements.csv", index=False)
    print(summary.round(3).to_string(index=False))
    print(rates[~isGerman].round(2).to_string(index=False))
    print(ratesFromHigherLevels(rates).round(2).to_string(index=False))
    drawFigure(flights, rates)
