"""How the dose from each particle changes with the weight of the body. Usage: python studyShielding.py particles|energies

particles fits the finished runs of studyBodies.py for each particle that enters the body and writes data/bodyParticleEffects.csv.
energies simulates neutrons alone in bands of energy, and writes data/neutronEnergyEffects.csv. Low-energy neutrons are stopped by tissue, while energetic
ones break up nuclei in it and make new particles; the bands show where one effect outweighs the other.

The numbers are the size exponents q of fitBodySize.py: the dose from a particle varies as (m / m_ref)^q at a given height, where
  - m is the weight of the body (kg) and m_ref that of the reference body,
  - q is negative when the extra tissue shields more than it adds in new particles."""
import sys

import numpy as np
import pandas as pd

from bodyAnalysis import weightedDose
from fitBodySize import fitExponent, kinds
from runSimulations import outputFolder, runAll, studyFolder
from studyBodies import eventCount

bandSeeds = (1, 2)
bandEdges = (0.0, 1.0, 20.0, 200.0, np.inf)  # MeV; the evaporation neutrons lie around 1 to 10 MeV and the cascade neutrons around 100 MeV
bandNames = ("neutronsBelow1", "neutrons1To20", "neutrons20To200", "neutronsAbove200")
bandBodies = ("male.reference", "female.reference", "male.fat100", "female.fat85", "male.muscular100", "female.muscular85")
speciesGroups = {"neutrons": ["neutron"], "protons": ["proton"], "muons": ["mu+", "mu-"], "electrons": ["e+", "e-"], "photons": ["gamma"], "all": None}


def simulatedDoses(spectrum):
    """Weighted doses of every finished body in a spectrum, by batch (dictionary of DataFrames), and a table with the sex, height, mass and method of each."""
    bodies = pd.read_csv(studyFolder / "bodyDoses.sizes.csv").set_index("body")[["sex", "height", "mass", "method"]]
    files = {body: sorted(outputFolder.glob(f"{body}.{spectrum}.{eventCount}.*.csv")) for body in bodies.index}
    return {body: weightedDose(found, outputFolder / f"{body}.body", bodies.sex[body]) for body, found in files.items() if found}, bodies


def exponents(doses, bodies, columns):
    """Size exponents of weight added as fat and muscle for a group of species (None for all), with their uncertainties, and the dose of the reference man."""
    batches = {body: table.reindex(columns=columns, fill_value=0.0).sum(axis=1) if columns else table.sum(axis=1) for body, table in doses.items()}
    table = bodies.loc[list(batches)].assign(doseRate=[values.mean() for values in batches.values()], doseRateUncertainty=[values.sem() for values in batches.values()]).reset_index()
    result = {}
    for tissue in ("fat", "muscle"):
        if table["method"].isin(kinds[tissue]).any():
            result[tissue], result[f"{tissue}Uncertainty"] = fitExponent(table, tissue)[:2]
    return result, batches["male.reference"].mean()


def writeTable(rows, fileName):
    """Writes (particle, exponents, dose of the reference man) rows with the share of each in the total, the largest dose of the table or the sum of the bands."""
    total = max(sum(dose for name, _, dose in rows if name != "all"), 1e-30)
    table = pd.DataFrame([{"spectrum": "midLatitude", "particle": name, "share": dose / total, **result} for name, result, dose in rows]).round(4)
    table.to_csv(studyFolder.parent / "data" / fileName, index=False)
    return table


def studyParticles():
    """Fits every kind of particle in the mid-latitude spectrum."""
    doses, bodies = simulatedDoses("midLatitude")
    return writeTable([(name, *exponents(doses, bodies, columns)) for name, columns in speciesGroups.items()], "bodyParticleEffects.csv")


def studyEnergies():
    """Runs and fits the energy bands of the neutrons in the mid-latitude spectrum."""
    spectrum = np.loadtxt(outputFolder / "midLatitude.spectrum")  # columns: energy (MeV), bin width, then flux and dose coefficient of each species; neutrons come first
    for name, low, high in zip(bandNames, bandEdges, bandEdges[1:]):
        band = spectrum.copy()
        band[:, 4::2] = 0.0
        band[(spectrum[:, 0] < low) | (spectrum[:, 0] >= high), 2] = 0.0
        np.savetxt(outputFolder / f"{name}.spectrum", band, fmt="%.6g")
    runAll([(body, name, eventCount, seed) for seed in bandSeeds for body in bandBodies for name in bandNames])
    return writeTable([(name, *exponents(*simulatedDoses(name), None)) for name in bandNames], "neutronEnergyEffects.csv")


if __name__ == "__main__":
    print({"particles": studyParticles, "energies": studyEnergies}[sys.argv[1]]().to_string())
