"""Compares the reference bodies with the ICRP 116 effective dose coefficients (isotropic): single energies, and the cockpit spectrum."""
import numpy as np

from bodyAnalysis import weightedDose
from runSimulations import outputFolder, runAll

speciesNames = ["neutron", "proton", "mu+", "mu-", "e-", "e+", "gamma"]
singleEnergies = [("neutron", 1.0), ("neutron", 20.0), ("neutron", 100.0), ("neutron", 1000.0), ("proton", 200.0), ("proton", 1000.0),
                  ("mu-", 1000.0), ("e-", 50.0), ("gamma", 1.0), ("gamma", 20.0)]  # MeV, where the doses at flight altitude come from
singleEvents, spectrumEvents, spectrumSeeds = 30000, 60000, (1, 2, 3)
spectrum = np.loadtxt(outputFolder / "midLatitude.spectrum")

jobs, expected = [], {}
for species, energy in singleEnergies:
    column, row = 2 + 2 * speciesNames.index(species), int(np.argmin(np.abs(np.log(spectrum[:, 0] / energy))))
    line = np.zeros(spectrum.shape[1])
    line[:2], line[column], line[column + 1] = spectrum[row, :2], 1.0, spectrum[row, column + 1]
    name = f"single_{species}_{energy:g}"
    np.savetxt(outputFolder / f"{name}.spectrum", line[None])
    expected[name] = spectrum[row, column + 1]
    jobs += [(f"{sex}.reference", name, singleEvents, 1) for sex in ("female", "male")]
jobs += [(f"{sex}.reference", "midLatitude", spectrumEvents, seed) for seed in spectrumSeeds for sex in ("female", "male")]
runAll(jobs)


def sexAverage(name, eventCount, seeds):
    """Weighted dose per batch, averaged over the two reference bodies, by species."""
    tables = [weightedDose([outputFolder / f"{sex}.reference.{name}.{eventCount}.{seed}.csv" for seed in seeds], outputFolder / f"{sex}.reference.body", sex)
              for sex in ("female", "male")]
    return (tables[0] + tables[1]) / 2


print(f"{'field':28s} {'simulated':>10s} {'ICRP 116':>10s} {'ratio':>7s} {'stat.':>6s}")
for name, coefficient in expected.items():
    dose = sexAverage(name, singleEvents, (1,)).sum(axis=1)
    print(f"{name:28s} {dose.mean():10.4g} {coefficient:10.4g} {dose.mean() / coefficient:7.3f} {dose.sem() / dose.mean():6.3f}")
doses = sexAverage("midLatitude", spectrumEvents, spectrumSeeds)
for index, species in enumerate(speciesNames + ["all"]):
    dose = doses.sum(axis=1) if species == "all" else doses[species]
    coefficient = sum((spectrum[:, 2 + 2 * k] * spectrum[:, 3 + 2 * k]).sum() for k in range(7) if species in ("all", speciesNames[k]))
    print(f"{'cockpit spectrum, ' + species:28s} {dose.mean():10.4g} {coefficient:10.4g} {dose.mean() / coefficient:7.3f} {dose.sem() / dose.mean():6.3f}")
