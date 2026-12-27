"""Derives the ratio between the Oulu neutron monitor and PARMA's prediction of it (spaceWeather.ouluNormalisation) from the days of
1996 to 2023, and checks the resulting solar activity index on the days from 2024 on, which are not used in the ratio."""
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from aircrewdose import spaceWeather
from aircrewdose.galacticDose import galacticDoseRates


def dailyComparison(firstYear, lastDate):
    """Oulu daily counts (counts/s) and PARMA's daily W-index (MV) on the days that have both."""
    counts = spaceWeather.ouluCounts(datetime(firstYear, 1, 1, tzinfo=timezone.utc), lastDate, resolution=1440)
    counts.index = counts.index.tz_localize(None).normalize()
    table = spaceWeather.dailyWIndexTable()
    commonDays = counts.index.intersection(table.index)
    return counts[commonDays].to_numpy(), table[commonDays].to_numpy()


wIndexValues, countRates = spaceWeather.monitorResponseCurve()
trainingCounts, trainingIndex = dailyComparison(1996, datetime(2023, 12, 31, tzinfo=timezone.utc))
normalisation = float(np.median(trainingCounts / np.interp(trainingIndex, wIndexValues, countRates)))
print(f"Normalisation from {len(trainingCounts)} days of 1996 to 2023: {normalisation:.6g}")
spaceWeather.ouluNormalisation = normalisation
testCounts, testIndex = dailyComparison(2024, datetime(2026, 12, 26, tzinfo=timezone.utc))
difference = spaceWeather.wIndexFromCounts(testCounts) - testIndex
print(f"Test on {len(testCounts)} days from 2024: W-index from the monitor minus PARMA's: median {np.median(difference):.1f} MV, "
      f"16th to 84th percentile {np.percentile(difference, 16):.1f} to {np.percentile(difference, 84):.1f} MV")
polarDose = galacticDoseRates(np.array([np.median(testIndex), np.median(testIndex) + np.median(difference)]), 0.0, 37000.0)["effectiveDose"]
print(f"Effect of the median difference on the polar dose rate at 37000 ft: {100 * (polarDose[1] / polarDose[0] - 1):+.1f} %")
