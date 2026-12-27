"""Dose rates from galactic cosmic rays with the PARMA 4 model (Sato 2015, https://doi.org/10.1371/journal.pone.0144679, and
Sato 2016, https://doi.org/10.1371/journal.pone.0160390)."""
import subprocess

import numpy as np
import pandas as pd

from .paths import parmaFolder

speciesNames = ["neutrons", "protons", "heavierIons", "muons", "electrons", "photons"]
freeAirGeometry = 10.0       # PARMA's local geometry parameter for free air, without an aircraft (Readme.txt of PARMA, Q6)
defaultAircraftMass = 245.0  # tonnes, the Airbus 340 of PARMA's neutron parametrisation (subroutines.cpp, variable airbus)
kilometresPerFoot = 0.3048e-3  # exact definition of the foot


def cockpitGeometry(aircraftMass):
    """PARMA's local geometry parameter in the cockpit of an aircraft of the given mass (tonnes): minus the mass in units of 100 t."""
    if not 0 < aircraftMass < 1000:
        raise ValueError("The aircraft mass must be between 0 and 1000 tonnes")
    return -aircraftMass / 100.0


def galacticDoseRates(wIndex, cutoffRigidity, altitude, geometry=freeAirGeometry):
    """Dose rates from galactic cosmic rays at a list of conditions.

    wIndex is PARMA's solar activity index (MV, higher when the Sun is more active), cutoffRigidity the vertical cutoff rigidity
    (GV), altitude the pressure altitude (feet), and geometry PARMA's local geometry parameter. Returns a DataFrame with one row per
    condition: the effective dose rate (ICRP Publication 116, isotropic, µSv/h) of each particle species and their sum
    effectiveDose, the ambient dose equivalent rate H*(10) as ambientDose (µSv/h), and the count rate of a 6-tube NM64 neutron
    monitor (hundreds of counts per hour)."""
    wIndex, cutoffRigidity, altitude, geometry = np.broadcast_arrays(np.atleast_1d(wIndex), cutoffRigidity, altitude, geometry)
    conditions = np.column_stack([wIndex, cutoffRigidity, np.maximum(altitude, 0.0) * kilometresPerFoot, geometry])
    conditionLines = "\n".join(" ".join(f"{value:.8g}" for value in condition) for condition in conditions)
    run = subprocess.run(["./parmaDoseRates"], cwd=parmaFolder, input=conditionLines, capture_output=True, text=True)
    rows = [line.split() for line in run.stdout.splitlines()]
    if run.returncode != 0 or len(rows) != len(conditions) or any(len(row) != 8 for row in rows):
        raise RuntimeError(f"PARMA failed: {run.stderr or run.stdout[-300:]}")
    doseRates = pd.DataFrame(np.array(rows, dtype=float), columns=speciesNames + ["ambientDose", "monitorCountRate"])
    doseRates.insert(0, "effectiveDose", doseRates[speciesNames].sum(axis=1))
    return doseRates
