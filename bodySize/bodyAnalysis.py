"""Effective-dose-like quantities from the organ scores of bodyDose.cc.

The weighted dose of one body is E = Σ_T w_T H_T, where
  - w_T is the tissue weighting factor of ICRP Publication 103 (2007), table 3 (dimensionless),
  - H_T is the equivalent dose of tissue T (µSv, or pSv per particle fluence in cm²): the radiation-weighted energy deposited in it over its mass.
The effective dose of ICRP is the mean of E over the female and male reference bodies. Red bone marrow is taken as the spongiosa of the bones,
weighted with their marrow mass, and the bone surface as all the spongiosa, which simplifies the ICRP method."""
from pathlib import Path

import numpy as np
import pandas as pd

from buildBody import referenceBodies, referenceFolder

# Tissue: (weighting factor, organ numbers of AM_organs.dat). The remainder shares its 0.12 equally between 13 tissues (ICRP 103, table 3).
mainTissues = {"colon": (0.12, range(76, 87, 2)), "lung": (0.12, (97, 99)), "stomach": (0.12, (72,)), "breast": (0.12, (62, 63, 64, 65)),
               "gonads": (0.08, (111, 112, 129, 130)), "bladder": (0.04, (137,)), "oesophagus": (0.04, (110,)), "liver": (0.04, (95,)),
               "thyroid": (0.04, (132,)), "brain": (0.01, (61,)), "salivaryGlands": (0.01, (120, 121)), "skin": (0.01, (122, 123, 124, 125))}
remainderTissues = {"adrenals": (1, 2), "extrathoracic": (3, 4), "gallBladder": (70,), "heart": (87,), "kidneys": (89, 90, 91, 92, 93, 94),
                    "lymphNodes": range(100, 106), "muscle": range(106, 110), "oralMucosa": (5, 6), "pancreas": (113,), "prostateOrUterus": (115, 139),
                    "smallIntestine": (74,), "spleen": (127,), "thymus": (131,)}
marrowWeight, boneSurfaceWeight, remainderWeight = 0.12, 0.01, 0.12
picosievertPerUnit = 0.1602176634  # pSv kg / MeV, from the elementary charge (SI definition)
batchCount = 20


def organMasses(bodyFile):
    """Mass (kg) of every organ number in a body written by buildBody.py."""
    lines = Path(bodyFile).read_text().splitlines()
    sizes = np.array(lines[0].split()[3:6], dtype=float)
    counts = np.bincount(np.fromfile(str(bodyFile) + ".raw", dtype=np.uint8), minlength=256)
    masses = np.zeros(256)
    for line in lines[1:]:
        organ, density = int(line.split()[0]), float(line.split()[1])
        masses[organ] = counts[organ] * density * np.prod(sizes) * 1e-6
    return masses


def marrowFractions(sex):
    """Red marrow mass fraction of every organ number (zero outside the spongiosa), from the ICRP 110 spongiosa table."""
    code = referenceBodies[sex]["code"]
    fractionOfMedium = {}
    for line in (referenceFolder / code / f"{code}_spongiosa.dat").read_text().splitlines()[1:]:
        fields = line.split()
        if len(fields) >= 4 and fields[0].isdigit():
            fractionOfMedium[int(fields[0])] = float(fields[1])
    fractions = np.zeros(256)
    for line in (referenceFolder / code / f"{code}_organs.dat").read_text(errors="replace").splitlines():
        fields = line.split()
        if len(fields) > 3 and fields[0].isdigit() and "spongiosa" in line:
            fractions[int(fields[0])] = fractionOfMedium.get(int(fields[-2]), 0.0)
    return fractions


def weightedDose(scoreFiles, bodyFile, sex):
    """Weighted dose of a body for each species (DataFrame: one row per batch of every score file, one column per species), in pSv per unit
    of the flux in the spectrum file. The scatter of the rows gives the statistical uncertainty."""
    masses, fractions = organMasses(bodyFile), marrowFractions(sex)
    spongiosa = np.where((fractions > 0) & (masses > 0))[0]
    organWeights = np.zeros(256)  # weight per unit of energy deposited in an organ: w_T / (mass of the tissue)

    def addTissue(weight, organs):
        """Adds a tissue with its weighting factor, shared by the mass of its organs."""
        organs = [organ for organ in organs if masses[organ] > 0]
        organWeights[organs] += weight / masses[organs].sum()

    for weight, organs in mainTissues.values():
        addTissue(weight, organs)
    for organs in remainderTissues.values():
        addTissue(remainderWeight / len(remainderTissues), organs)
    addTissue(boneSurfaceWeight, spongiosa)
    organWeights[spongiosa] += marrowWeight * fractions[spongiosa] / (masses[spongiosa] * fractions[spongiosa]).sum()
    tables = []
    for scoreFile in scoreFiles:
        scores = pd.read_csv(scoreFile)
        scores["dose"] = scores["weightedEnergy"] * organWeights[scores["organ"]] * picosievertPerUnit
        tables.append(scores.pivot_table(index="batch", columns="species", values="dose", aggfunc="sum", fill_value=0.0).reindex(range(batchCount), fill_value=0.0))
    return pd.concat(tables, ignore_index=True).fillna(0.0)


def tissueDoses(scoreFiles, bodyFile, sex):
    """Equivalent dose of every tissue, summed over the species (DataFrame: one row per batch, one column per tissue), in pSv per unit of the
    flux in the spectrum file."""
    masses, fractions = organMasses(bodyFile), marrowFractions(sex)
    tissues = {name: list(organs) for name, (_, organs) in mainTissues.items()} | {name: list(organs) for name, organs in remainderTissues.items()}
    tables = []
    for scoreFile in scoreFiles:
        scores = pd.read_csv(scoreFile)
        energies = scores.pivot_table(index="batch", columns="organ", values="weightedEnergy", aggfunc="sum", fill_value=0.0)
        energies = energies.reindex(index=range(batchCount), columns=range(256), fill_value=0.0).fillna(0.0).to_numpy()
        doses = {name: energies[:, organs].sum(axis=1) / masses[organs].sum() for name, organs in tissues.items() if masses[organs].sum() > 0}
        spongiosa = np.where((fractions > 0) & (masses > 0))[0]
        doses["redMarrow"] = (energies[:, spongiosa] * fractions[spongiosa]).sum(axis=1) / (masses[spongiosa] * fractions[spongiosa]).sum()
        tables.append(pd.DataFrame(doses) * picosievertPerUnit)
    return pd.concat(tables, ignore_index=True)
