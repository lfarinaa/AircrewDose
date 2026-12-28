"""The bodies of the study: builds them, simulates them in the cockpit spectra, and writes bodyDoses and tissueDoses tables.
Usage: python studyBodies.py sizes|equator|extra|summary

Every ratio is taken to the reference body of the same sex. A body whose weight changes with its height at the same girth is 'girth'
scaled with the reference mass per length."""
import sys

import pandas as pd

from bodyAnalysis import tissueDoses, weightedDose
from buildBody import buildBody, writeBody
from runSimulations import outputFolder, runAll, studyFolder

eventCount, seeds = 200000, (1, 2, 3, 4, 5)  # one million particles per body, for a statistical uncertainty near 1 %
extraSeeds = range(6, 16)  # further runs of the bodies that every comparison leans on, at mid-latitude
# name: (sex, height in cm, weight in kg, method)
sizedBodies = {"male.light": ("male", 176, 58, "girth"), "male.girth100": ("male", 176, 100, "girth"), "male.fat100": ("male", 176, 100, "fat"),
               "male.girth130": ("male", 176, 130, "girth"), "male.fat130": ("male", 176, 130, "fat"),
               "male.muscular100": ("male", 176, 100, "muscle"), "male.muscle100": ("male", 176, 100, "muscleLayer"),
               "male.short": ("male", 160, 73 * 160 / 176, "girth"), "male.tall": ("male", 195, 73 * 195 / 176, "girth"),
               "female.light": ("female", 163, 48, "girth"), "female.girth85": ("female", 163, 85, "girth"), "female.fat85": ("female", 163, 85, "fat"),
               "female.girth110": ("female", 163, 110, "girth"), "female.fat110": ("female", 163, 110, "fat"),
               "female.muscular85": ("female", 163, 85, "muscle"), "female.muscle85": ("female", 163, 85, "muscleLayer"),
               "female.short": ("female", 150, 60 * 150 / 163, "girth"), "female.tall": ("female", 180, 60 * 180 / 163, "girth")}


def buildAll():
    """Writes the missing body files and returns a table with the sex, height, mass and method of every body."""
    rows = [("male.reference", "male", 176, 73.0, "reference"), ("female.reference", "female", 163, 60.0, "reference")]
    for name, (sex, height, weight, method) in sizedBodies.items():
        organs, voxel, mass = buildBody(sex, height, weight, method)
        writeBody(outputFolder / f"{name}.body", sex, organs, voxel)
        rows.append((name, sex, height, mass, method))
    return pd.DataFrame(rows, columns=["body", "sex", "height", "mass", "method"]).set_index("body")


def summarise(bodies, spectrum):
    """Weighted dose rates (µSv/h) of every body in one spectrum, their ratios to the reference body with statistical uncertainties, and the
    ratios for neutrons alone; and the ratios of the tissue doses."""
    perHour = 3600e-6  # pSv/s to µSv/h
    scoreFiles = {name: sorted(outputFolder.glob(f"{name}.{spectrum}.{eventCount}.*.csv")) for name in bodies.index}  # all finished seeds
    doses = {name: weightedDose(scoreFiles[name], outputFolder / f"{name}.body", bodies.sex[name]) * perHour for name in bodies.index}
    tissues = {name: tissueDoses(scoreFiles[name], outputFolder / f"{name}.body", bodies.sex[name]) * perHour for name in bodies.index}
    rows, tissueRows = [], []
    for name in bodies.index:
        reference = f"{bodies.sex[name]}.reference"
        total, referenceTotal = doses[name].sum(axis=1), doses[reference].sum(axis=1)
        ratio = total.mean() / referenceTotal.mean()
        neutronRatio = doses[name]["neutron"].mean() / doses[reference]["neutron"].mean()
        relativeErrors = [(table.sem() / table.mean()) ** 2 for table in (total, referenceTotal)]
        rows.append({"body": name, "spectrum": spectrum, "doseRate": total.mean(), "doseRateUncertainty": total.sem(), "ratio": ratio, "ratioUncertainty": ratio * sum(relativeErrors) ** 0.5,
                     "neutronRatio": neutronRatio})
        for tissue in tissues[name].columns:
            values, referenceValues = tissues[name][tissue], tissues[reference][tissue]
            tissueRatio = values.mean() / referenceValues.mean()
            tissueRows.append({"body": name, "spectrum": spectrum, "tissue": tissue, "doseRate": values.mean(), "ratio": tissueRatio,
                               "ratioUncertainty": tissueRatio * ((values.sem() / values.mean()) ** 2 + (referenceValues.sem() / referenceValues.mean()) ** 2) ** 0.5})
    return pd.DataFrame(rows), pd.DataFrame(tissueRows)


if __name__ == "__main__":
    # Stages: the heights and weights, a subset at the equator, further seeds, and only the summary of the finished runs
    stage = sys.argv[1]
    bodies = buildAll()
    stageBodies = {"sizes": list(bodies.index), "equator": ["male.reference", "female.reference", "male.fat130", "female.fat110", "male.light", "female.light"]}
    if stage == "extra":  # adds the further seeds, then summarises all the mid-latitude runs again
        runAll([(name, "midLatitude", eventCount, seed) for seed in extraSeeds for name in ("male.reference", "female.reference", "male.fat100", "female.fat85", "male.muscular100", "female.muscular85")])
        stage = "sizes"
    if stage == "summary":
        stage, bodies = "sizes", bodies[[any(outputFolder.glob(f"{name}.midLatitude.{eventCount}.*.csv")) for name in bodies.index]]
        stageBodies["sizes"] = list(bodies.index)
        seeds = ()
    selected = bodies.loc[stageBodies[stage]]
    spectrum = "equator" if stage == "equator" else "midLatitude"
    print(selected.round(1).to_string(), flush=True)
    runAll([(name, spectrum, eventCount, seed) for name in selected.index for seed in seeds])
    doses, tissues = summarise(selected, spectrum)
    doses.join(bodies, on="body").to_csv(studyFolder / f"bodyDoses.{stage}.csv", index=False)
    tissues.to_csv(studyFolder / f"tissueDoses.{stage}.csv", index=False)
    print(doses.round(3).to_string())
