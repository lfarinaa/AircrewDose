"""Dose of the same flights at solar minimum, solar maximum and during the storms of November 2025 and January 2026.

The path of a route is the assumed one and stays the same, so that only the space weather changes. The galactic part follows the W-index of
PARMA (MV, higher at high solar activity) and the solar part the GOES-19 protons. Writes solarCycle.csv and stormFlights.csv next to
this file; the figures read those tables."""
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from aircrewdose.calculator import computeFlightDose  # noqa: E402
from aircrewdose.flightPath import assumedFlightPath  # noqa: E402
from aircrewdose.spaceWeather import dailyWIndexTable, meanWIndex, solarCycleYears, solarMaximumYears, solarMinimumYears  # noqa: E402

studyFolder = Path(__file__).resolve().parent
routes = [("MAD", "JFK"), ("LHR", "JFK"), ("JFK", "HKG"), ("MAD", "BOG")]  # Atlantic, northern Atlantic, near the pole, towards the equator
quietKp = 0.0
storms = {"November 2025": datetime(2025, 11, 10), "January 2026": datetime(2026, 1, 18)}
stormHours = range(0, 120, 3)  # take-off times after the start of the window


def activityLevels():
    """W-index (MV) of the reference (mean of the years 1997 to 2019, two whole solar cycles), of the solar minima and maxima, and of 2026."""
    table = dailyWIndexTable()
    return {"reference": meanWIndex(solarCycleYears), "solar minimum": meanWIndex(solarMinimumYears), "solar maximum": meanWIndex(solarMaximumYears), "2026 so far": meanWIndex([2026]),
            "lowest day since 1997": float(table["1997":].min()), "highest day since 1997": float(table["1997":].max())}


def solarCycleDoses():
    """Galactic dose (µSv) of every route at the activity levels, in a quiet geomagnetic field."""
    rows = []
    for departure, arrival in routes:
        path = assumedFlightPath(departure, arrival, datetime(2026, 1, 15, 10))
        for level, wIndex in activityLevels().items():
            dose = computeFlightDose(path, wIndex=wIndex, kpIndex=quietKp, useLiveProtons=False, withComparisons=False)
            rows.append({"route": f"{departure}-{arrival}", "level": level, "wIndex": wIndex, "galacticDose": dose.galacticDose})
    return pd.DataFrame(rows)


def stormDoses():
    """Doses (µSv) of the routes for take-offs every three hours through both storms, with the recorded activity, Kp and protons."""
    flights = [(storm, departure, arrival, start.replace(tzinfo=timezone.utc) + timedelta(hours=hour))
               for storm, start in storms.items() for departure, arrival in routes for hour in stormHours]

    def computeRow(flight):
        """Table row of one flight (storm, departure, arrival, take-off time)."""
        storm, departure, arrival, takeOff = flight
        dose = computeFlightDose(assumedFlightPath(departure, arrival, takeOff), withComparisons=False)
        return {"storm": storm, "route": f"{departure}-{arrival}", "takeOff": takeOff, "galacticDose": dose.galacticDose, "solarDose": dose.solarDose,
                "wIndex": dose.solarActivity.wIndex, "highestKp": np.nanmax(dose.profile["kpIndex"]), "notes": " ".join(dose.notes)}

    with ThreadPoolExecutor(4) as executor:  # most of the time goes to waiting for the Kp service
        return pd.DataFrame(list(executor.map(computeRow, flights)))


if __name__ == "__main__":
    cycle = solarCycleDoses()
    cycle.to_csv(studyFolder / "solarCycle.csv", index=False)
    print(cycle.pivot(index="level", columns="route", values="galacticDose").assign(wIndex=cycle.groupby("level").wIndex.first()).sort_values("wIndex").round(1).to_string())
    doses = stormDoses()
    doses.to_csv(studyFolder / "stormFlights.csv", index=False)
