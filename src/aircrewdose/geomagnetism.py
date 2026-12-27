"""Geomagnetic shielding: the vertical cutoff rigidity, the lowest rigidity (momentum per charge, GV) at which a particle from
space reaches a location from the vertical."""
from functools import lru_cache

import numpy as np

from .paths import cutoffGridFolder, parmaFolder

# Grids of OpenCARI (thirdParty/opencari/data/derived/cutoff_grids/manifest.json): effective vertical cutoffs at 20 km, traced in
# the IGRF-14 geomagnetic field, on a 1 degree grid (latitudes -89 to 89, longitudes 0 to 359 east). The 2030 one is a forecast.
gridEpochs = {2015.0: "OPEN2015.npz", 2020.0: "OPEN2020.npz", 2025.0: "OPEN2025.npz", 2030.0: "OPEN2030F.npz"}
stormThreshold = 5.0  # Kp index from which the storm correction applies (Copeland 2019, DOT/FAA/AM-19/04, section on Kp)


@lru_cache(maxsize=None)
def readEpochGrid(epoch):
    """Cutoff rigidities (GV) of one OpenCARI epoch on latitudes -90 to 90 and longitudes 0 to 360 (each pole is given the mean of the
    nearest latitude circle, and longitude 360 repeats 0)."""
    grid = np.load(cutoffGridFolder / gridEpochs[epoch])["smooth"].astype(float)
    grid = np.vstack([np.full(360, grid[0].mean()), grid, np.full(360, grid[-1].mean())])
    return np.hstack([grid, grid[:, :1]])


@lru_cache(maxsize=1)
def readParmaGrid():
    """Cutoff rigidities (GV) of the PARMA table, on the same grid as readEpochGrid; used for flights before 2015."""
    table = np.loadtxt(parmaFolder / "input" / "CORdata.inp", skiprows=2)
    longitudeIndex, latitudeIndex = np.round(table[:, 0]).astype(int) % 360, np.round(table[:, 1]).astype(int) + 90
    grid = np.full((181, 360), np.nan)
    grid[latitudeIndex, longitudeIndex] = table[:, 2]
    if np.isnan(grid).any():
        raise ValueError("The PARMA cutoff table does not cover the 1 degree grid")
    return np.hstack([grid, grid[:, :1]])


def cutoffGrid(decimalYear):
    """Cutoff grid (GV) of a date, linear in time between the OpenCARI epochs, held at the last one, and PARMA's before 2015."""
    epochs = sorted(gridEpochs)
    if decimalYear < epochs[0]:
        return readParmaGrid()
    if decimalYear >= epochs[-1]:
        return readEpochGrid(epochs[-1])
    upperIndex = int(np.searchsorted(epochs, decimalYear, side="right"))
    lowerEpoch, upperEpoch = epochs[upperIndex - 1], epochs[upperIndex]
    weight = (decimalYear - lowerEpoch) / (upperEpoch - lowerEpoch)
    return (1 - weight) * readEpochGrid(lowerEpoch) + weight * readEpochGrid(upperEpoch)


def quietCutoffRigidity(latitude, longitude, decimalYear):
    """Vertical cutoff rigidity (GV) of positions (degrees) in quiet geomagnetic conditions, bilinear in the 1 degree grid."""
    grid = cutoffGrid(decimalYear)
    rowPosition, columnPosition = np.asarray(latitude, dtype=float) + 90.0, np.asarray(longitude, dtype=float) % 360.0
    row = np.clip(np.floor(rowPosition).astype(int), 0, 179)
    column = np.clip(np.floor(columnPosition).astype(int), 0, 359)
    rowWeight, columnWeight = rowPosition - row, columnPosition - column
    return ((1 - rowWeight) * ((1 - columnWeight) * grid[row, column] + columnWeight * grid[row, column + 1])
            + rowWeight * ((1 - columnWeight) * grid[row + 1, column] + columnWeight * grid[row + 1, column + 1]))


def stormCutoffRigidity(quietCutoff, kpIndex):
    """Lowers the cutoff rigidity during a geomagnetic storm.

    From Kp = 5 the cutoff is the mean of the quiet value and the storm value of the CREME model, R (1 - 0.54 exp(-R / 2.9)), where
      - R is the quiet vertical cutoff rigidity (GV),
      - Kp is the planetary geomagnetic activity index (0 to 9).
    Sources: Adams, Letaw and Smart (1983), NRL Memorandum Report 5099, eq. 2; the averaging is that of Copeland (2019),
    DOT/FAA/AM-19/04, eqs. 8 and 9. The report prints the storm value without its leading factor R, which would raise the cutoff
    near the poles during a storm; the form of the original source is used here."""
    stormValue = quietCutoff * (1.0 - 0.54 * np.exp(-quietCutoff / 2.9))
    return np.where(np.asarray(kpIndex) >= stormThreshold, 0.5 * (quietCutoff + stormValue), quietCutoff)
