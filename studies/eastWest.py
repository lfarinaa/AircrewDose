"""Eastbound against westbound flights, and the effect of the time of day. Writes studies/eastWest.csv, studies/dailyCycle.csv and docs/figures/eastWest.png.

The published flight profiles of EURADOS Report 2012-03 (key bottollier2012, data/euradosFlights.csv) contain four city pairs in both directions, with their own routes,
levels and durations. Their galactic doses are computed at the same solar activity, in a quiet magnetic field.

The daily cycle comes from the Oulu neutron monitor: cosmic rays arrive slightly more often from the direction that a place faces shortly after noon. The dose rate is multiplied by
1 + β ε(t), where
  - ε(t) is the mean relative deviation of the count rate from its 25-hour mean at the local solar time t of the aircraft (dimensionless),
  - β is the relative change of the dose rate per relative change of the count rate, from PARMA for a change of solar activity (dimensionless). The daily cycle involves more energetic particles than
    solar activity does, so β is, if anything, too large.
Not included: the small change of the magnetic shielding between day and night."""
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

studyFolder = Path(__file__).resolve().parent
sys.path.insert(0, str(studyFolder.parent / "src"))
from aircrewdose.calculator import computeFlightDose  # noqa: E402
from aircrewdose.flightPath import FlightPath, sampleWaypoints  # noqa: E402
from aircrewdose.plotStyle import directionStyles, figureSettings  # noqa: E402
from aircrewdose.spaceWeather import meanWIndex, monitorResponseCurve, ouluCounts, ouluLongitude, solarCycleYears  # noqa: E402

# city pair: (eastbound flight, westbound flight), numbers of data/euradosFlights.csv
pairs = {"Paris and New York": (10, 9), "Paris and San Francisco": (15, 19), "Paris and Tokyo": (12, 13), "Johannesburg and Sydney": (14, 20)}
cycleYears = (2008, 2009, 2014, 2024, 2025)  # two years at solar minimum and three at solar maximum
largestDeviation = 0.03  # Placeholder: hours that deviate more belong to storms or faults and are left out
shownPair = "Paris and New York"


def publishedPath(number):
    """The published flight as a path that starts at 00:00 UTC on 20 March 2015 (an equinox; the date only selects the magnetic field)."""
    points = pd.read_csv(studyFolder.parent / "data" / "euradosFlights.csv").query("flight == @number")
    return sampleWaypoints(FlightPath(datetime(2015, 3, 20, tzinfo=timezone.utc), points["elapsedTime"].to_numpy(float), points["latitude"].to_numpy(float), points["longitude"].to_numpy(float),
                                      100.0 * points["flightLevel"].to_numpy(float), f"flight {number}", False))


def dailyCycle():
    """Mean relative deviation of the Oulu count rate in each hour of local solar time (Series indexed by the middle of the hour), and its scatter between the years."""
    def halfYear(start):
        """Hourly counts of half a year."""
        return ouluCounts(start, datetime(start.year + (start.month == 7), 1 if start.month == 7 else 7, 1, tzinfo=timezone.utc))
    with ThreadPoolExecutor(2) as executor:
        counts = pd.concat(executor.map(halfYear, [datetime(year, month, 1, tzinfo=timezone.utc) for year in cycleYears for month in (1, 7)]))
    counts = counts[~counts.index.duplicated()]
    deviation = counts / counts.rolling(25, center=True, min_periods=20).mean() - 1
    deviation = deviation[deviation.abs() < largestDeviation]
    localTime = (deviation.index.hour + 0.5 + ouluLongitude / 15) % 24
    yearly = deviation.groupby([deviation.index.year, localTime]).mean().unstack(0)
    return pd.DataFrame({"deviation": yearly.mean(axis=1), "scatter": yearly.std(axis=1)}).rename_axis("localTime")


def doseResponse(path, wIndex):
    """β for a path: relative change of the dose over the relative change of the Oulu count rate, for 10 MV around the given W-index."""
    dose = [computeFlightDose(path, wIndex=wIndex + step, kpIndex=0.0, useLiveProtons=False, withComparisons=False).galacticDose for step in (-5.0, 5.0)]
    counts = np.interp([wIndex - 5.0, wIndex + 5.0], *monitorResponseCurve())
    return np.log(dose[1] / dose[0]) / np.log(counts[1] / counts[0])


def timeOfDayEffect(path, doseRate, cycle, response):
    """Relative change of the flight dose for take-offs at every full hour (UTC)."""
    hours = path.elapsedTime / 60
    localAxis = np.concatenate([cycle.index - 24, cycle.index, cycle.index + 24])
    effect = []
    for takeOff in range(24):
        localTime = (takeOff + hours + path.longitude / 15) % 24
        effect.append(response * np.trapezoid(doseRate * np.interp(localTime, localAxis, np.tile(cycle["deviation"], 3)), hours) / np.trapezoid(doseRate, hours))
    return np.array(effect)


def main():
    """Computes the tables and draws the figure."""
    cycle, wIndex = dailyCycle(), meanWIndex(solarCycleYears)
    rows, shown = [], {}
    for pair, numbers in pairs.items():
        for direction, number in zip(("eastbound", "westbound"), numbers):
            path = publishedPath(number)
            dose = computeFlightDose(path, wIndex=wIndex, kpIndex=0.0, useLiveProtons=False, withComparisons=False)
            response = doseResponse(path, wIndex)
            effect = timeOfDayEffect(path, dose.profile["galacticDoseRate"].to_numpy(), cycle, response)
            rows.append({"pair": pair, "direction": direction, "duration": path.elapsedTime[-1] / 60, "dose": dose.galacticDose, "meanDoseRate": dose.galacticDose / (path.elapsedTime[-1] / 60), "response": response,
                         "largestIncrease": effect.max(), "highestDoseTakeOff": int(effect.argmax()), "largestDecrease": effect.min(), "lowestDoseTakeOff": int(effect.argmin())})
            if pair == shownPair:
                shown[direction] = effect
    table = pd.DataFrame(rows)
    table.round(5).to_csv(studyFolder / "eastWest.csv", index=False)
    cycle.round(6).to_csv(studyFolder / "dailyCycle.csv")
    print(table.round(4).to_string())
    draw(table, cycle, shown)


def draw(table, cycle, shown):
    """Doses of both directions, the daily cycle, and its effect on one city pair."""
    plt.rcParams.update(figureSettings)
    figure, (doseAxes, cycleAxes, effectAxes) = plt.subplots(1, 3, figsize=(13, 4), gridspec_kw={"width_ratios": (1.5, 1, 1)})
    positions = np.arange(len(pairs))
    for shift, direction in ((0.13, "eastbound"), (-0.13, "westbound")):
        chosen = table[table["direction"] == direction]
        doseAxes.plot(chosen["dose"], positions + shift, label=direction, markersize=8, **{**directionStyles[direction], "linestyle": "none"})
        for dose, position, duration in zip(chosen["dose"], positions + shift, chosen["duration"]):
            doseAxes.annotate(f"{duration:.1f} h", (dose, position), xytext=(9, 0), textcoords="offset points", va="center", fontsize=9)
    doseAxes.set_yticks(positions, [pair.replace(" and ", "\nand ") for pair in pairs])
    doseAxes.tick_params(axis="y", which="both", length=0)
    doseAxes.set(xlabel="Galactic effective dose (µSv)", ylim=(-0.6, len(pairs) - 0.4), xlim=(0, 1.2 * table["dose"].max()))
    doseAxes.invert_yaxis()
    doseAxes.legend(loc="lower left")
    cycleAxes.errorbar(cycle.index, 100 * cycle["deviation"], 100 * cycle["scatter"], color="black", marker="o", markersize=5, linewidth=2.2, capsize=3)
    cycleAxes.set(xlabel="Local solar time (h)", ylabel="Count rate at Oulu, deviation (%)", xlim=(0, 24), ylim=(-0.65, 0.65), xticks=range(0, 25, 6))
    for direction, effect in shown.items():
        effectAxes.plot(range(25), 100 * np.append(effect, effect[0]), label=direction, markevery=3, markersize=7, linewidth=2.4, **directionStyles[direction])
    effectAxes.set(xlabel="Take-off (UTC, h)", ylabel=f"Change of the dose, {shownPair} (%)", xlim=(0, 24), ylim=(-0.65, 0.95), xticks=range(0, 25, 6))
    effectAxes.legend(loc="upper right")
    for axes in (cycleAxes, effectAxes):
        axes.axhline(0, color="gray", linewidth=1.2)
    figure.tight_layout()
    figure.savefig(studyFolder.parent / "docs" / "figures" / "eastWest.png", bbox_inches="tight")


if __name__ == "__main__":
    main()
