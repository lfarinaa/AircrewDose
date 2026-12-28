"""Compares this calculator and CARI-7A with the 23 reference flights of the European Radiation Dosimetry Group (EURADOS Report 2012-03, key bottollier2012). Writes studies/eurados.csv and
docs/figures/eurados.png.

The report gives the route, the flight levels and the times of each flight (data/euradosFlights.csv) and the route doses of 11 codes, of which the median is compared (data/euradosMedians.csv).
All flights are computed for two dates, 12 September 2007 (near solar minimum) and 18 August 2000 (near solar maximum), section 2.2 of the report. The quantity is the ambient dose equivalent
H*(10), because the effective doses of the report follow the older ICRP Publication 60. The route doses of the codes scatter around the median by 9 % (one standard deviation), and differ from it by
less than about 30 % at a confidence level of 95 % (section 4). The test testEuradosReferenceFlights checks this calculator against these two numbers."""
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
sys.path[:0] = [str(studyFolder.parent / "src"), str(studyFolder)]
from aircrewdose.calculator import integrateOverFlight  # noqa: E402
from aircrewdose.flightPath import FlightPath, sampleWaypoints  # noqa: E402
from aircrewdose.galacticDose import cockpitGeometry, defaultAircraftMass, freeAirGeometry, galacticDoseRates  # noqa: E402
from aircrewdose.geomagnetism import quietCutoffRigidity  # noqa: E402
from aircrewdose.plotStyle import codeStyles, figureSettings  # noqa: E402
from aircrewdose.spaceWeather import dailyWIndexTable  # noqa: E402
from compareWithMeasurements import cariRate, codes  # noqa: E402

referenceDates = {"SolarMinimum": datetime(2007, 9, 12, tzinfo=timezone.utc), "SolarMaximum": datetime(2000, 8, 18, tzinfo=timezone.utc)}  # section 2.2 of the report
codeScatter, codeLimit = 0.09, 0.30  # section 4 of the report: relative standard deviation of the H*(10) of the codes around their median, and their largest difference at 95 % confidence


def compareReferenceFlights(conditions=tuple(referenceDates), onlyCockpit=False, stepLength=4.0):
    """Ambient dose equivalents (µSv) of the 23 flights at the given dates (keys of referenceDates), computed every stepLength minutes: the median of the report, this calculator in the cockpit and,
    unless onlyCockpit, outside the aircraft, and CARI-7A. Steps of 10 instead of 4 minutes change no dose by more than 0.4 %."""
    flights = pd.read_csv(studyFolder.parent / "data" / "euradosFlights.csv")
    medians = pd.read_csv(studyFolder.parent / "data" / "euradosMedians.csv", index_col="flight")
    activity, rows = dailyWIndexTable(), []
    for condition in conditions:
        date = referenceDates[condition]
        for number, points in flights.groupby("flight"):
            path = sampleWaypoints(FlightPath(date, points["elapsedTime"].to_numpy(float), points["latitude"].to_numpy(float), points["longitude"].to_numpy(float),
                                              100.0 * points["flightLevel"].to_numpy(float), f"flight {number}", False), stepLength)
            cutoff = quietCutoffRigidity(path.latitude, path.longitude, date.year + date.month / 12)
            wIndex = activity.loc[pd.Timestamp(date.date())]
            rates = {"cockpit": galacticDoseRates(wIndex, cutoff, path.altitude, cockpitGeometry(defaultAircraftMass))["ambientDose"]}
            if not onlyCockpit:
                rates["outside"] = galacticDoseRates(wIndex, cutoff, path.altitude, freeAirGeometry)["ambientDose"]
                rates["cari"] = [cariRate(float(latitude), float(longitude), float(altitude), date) for latitude, longitude, altitude in zip(path.latitude, path.longitude, path.altitude)]
            rows.append({"condition": condition, "flight": number, "departure": points["departure"].iloc[0], "arrival": points["arrival"].iloc[-1], "median": medians.loc[number, f"ambientDose{condition}"],
                         **{name: integrateOverFlight(rate, path.elapsedTime) for name, rate in rates.items()}})
    return pd.DataFrame(rows)


def drawFigure(comparison):
    """Calculated dose over the median of the report for each flight, at solar minimum and maximum."""
    plt.rcParams.update(figureSettings)
    figure, axes = plt.subplots(1, 2, figsize=(12.5, 4.6), sharey=True, layout="constrained")
    for axis, (condition, label) in zip(axes, (("SolarMinimum", "Solar minimum, 12 September 2007"), ("SolarMaximum", "Solar maximum, 18 August 2000"))):
        table = comparison[comparison.condition == condition]
        for name in ("cockpit", "cari"):
            axis.plot(table["flight"], table[name] / table["median"], linestyle="none", label=codes[name], markersize=8, markeredgewidth=1.8, **{key: codeStyles[name][key] for key in ("color", "marker", "fillstyle")})
        axis.axhline(1, color="0.4", linewidth=1.2)
        for size, style, name in ((codeScatter, "--", "Scatter of the 11 codes, 9 %"), (codeLimit, ":", "Largest difference (95 %), 30 %")):
            axis.axhline(1 + size, color="0.4", linestyle=style, linewidth=1.8, label=name)
            axis.axhline(1 - size, color="0.4", linestyle=style, linewidth=1.8)
        axis.set(title=label, xlabel="Reference flight, in order of dose", xticks=range(1, 24, 2), ylim=(0.6, 1.75))
    axes[0].set_ylabel("Calculated / median of 11 codes")
    axes[0].legend(ncols=2, loc="upper center", fontsize=9.5)
    figure.savefig(studyFolder.parent / "docs" / "figures" / "eurados.png")


if __name__ == "__main__":
    with ProcessPoolExecutor(2) as executor:
        comparison = pd.concat(executor.map(compareReferenceFlights, [(condition,) for condition in referenceDates]), ignore_index=True)
    comparison.round(2).to_csv(studyFolder / "eurados.csv", index=False)
    ratios = comparison[list(codes)].div(comparison["median"], axis=0).groupby(comparison["condition"])
    print(pd.concat({"mean": ratios.mean(), "scatter": ratios.std(), "lowest": ratios.min(), "highest": ratios.max()}).round(3).to_string())
    drawFigure(comparison)
