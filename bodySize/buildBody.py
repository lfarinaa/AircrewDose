"""Builds a voxel body of a chosen height and weight from an ICRP Publication 110 reference body (key icrp110), for bodyDose.cc.

The reference body is stretched along its axis to the height. The weight is then reached in one of four ways:
  - girth: all tissues are scaled across the axis, so organs, muscle and fat grow or shrink together;
  - fat: adipose tissue is added under the skin below the head, one voxel at a time (only for bodies heavier than the stretched one);
  - muscle: the muscles of the trunk, arms and legs grow outwards into the fat, and the same volume of fat is added under the skin, so
    the mass of fat does not change. Growing the muscle into the soft tissue around it follows Smither et al. 2025 (key smither2025);
  - muscleLayer: a layer of muscle under the skin, on top of the fat, kept for comparison with the earlier results."""
import argparse
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.ndimage import binary_dilation, distance_transform_edt

referenceFolder = Path(__file__).resolve().parents[1] / "thirdParty/icrp110/ICRPdata/ICRP110_g4dat/P110_data_V1.2"
# Voxel counts (x, y, z), voxel sizes (mm), height (cm) and mass (kg) of the reference bodies (ICRP Publication 110, table 5.1; README of
# the Geant4 example ICRP110_HumanPhantoms)
referenceBodies = {"male": {"code": "AM", "shape": (254, 127, 222), "voxel": (2.137, 2.137, 8.0), "height": 176.0, "mass": 73.0},
                   "female": {"code": "AF", "shape": (299, 137, 348), "voxel": (1.775, 1.775, 4.84), "height": 163.0, "mass": 60.0}}
extraSkin = 141  # optional skin slices above the head and below the feet, not part of the reference mass (README.txt of the ICRP data)
residualTissueTrunk, muscleTrunk, skinTrunk, mandibleOrgans = 117, 107, 123, (39, 40)  # organ numbers of AM_organs.dat and AF_organs.dat


def readSlice(sliceFile, shape):
    """Organ numbers [y][x] of one slice file: a header with the voxel counts along x, y and z, then the voxels, x changing fastest."""
    values = np.array(sliceFile.read_text().split(), dtype=int)
    if tuple(values[:3]) != shape or len(values) != 3 + shape[0] * shape[1]:
        raise ValueError(f"Unexpected content in {sliceFile}")
    return values[3:].reshape(shape[1], shape[0])


@lru_cache(maxsize=None)
def readReference(sex):
    """Organ numbers [z][y][x] of a reference body, and its organ table: a dictionary from organ number to (medium, density in g/cm³)."""
    body = referenceBodies[sex]
    folder = referenceFolder / body["code"]
    sliceFiles = [referenceFolder.parent / body["code"] / f"{body['code']}_slice{number}.g4dat" for number in range(1, body["shape"][2] + 1)]
    slices = [readSlice(sliceFile, body["shape"]) for sliceFile in sliceFiles]  # from the toes up
    organs = np.stack(slices).astype(np.uint8)
    organs[organs == extraSkin] = 0
    table = {}
    for line in (folder / f"{body['code']}_organs.dat").read_text(errors="replace").splitlines():
        fields = line.split()
        if len(fields) > 3 and fields[0].isdigit():
            table[int(fields[0])] = (int(fields[-2]), float(fields[-1]))
    return organs, table


def bodyMass(organs, table, voxel):
    """Mass (kg) of a voxel body; voxel holds the voxel sizes (mm)."""
    counts = np.bincount(organs.ravel(), minlength=256)
    return sum(counts[organ] * density for organ, (_, density) in table.items()) * np.prod(voxel) * 1e-6


def buildBody(sex, height, weight, method):
    """Returns the organ numbers [z][y][x], the voxel sizes (mm) and the mass (kg) of a body of the given height (cm) and weight (kg).
    method says how the weight changes: see the top of this file."""
    organs, table = readReference(sex)
    voxel = np.array(referenceBodies[sex]["voxel"])
    voxel[2] *= height / referenceBodies[sex]["height"]
    mass = bodyMass(organs, table, voxel)
    if method == "girth":
        voxel[:2] *= np.sqrt(weight / mass)
        return organs, voxel, weight
    tissue = {"fat": residualTissueTrunk, "muscle": residualTissueTrunk, "muscleLayer": muscleTrunk}[method]
    layer = 0
    while mass < weight:
        grown = addLayer(organs, tissue, layer)
        if method == "muscle":
            grown = growMuscle(grown, voxel, tissueVolume(grown, residualTissueTrunk) - tissueVolume(organs, residualTissueTrunk))
        newMass = bodyMass(grown, table, voxel)
        if newMass - weight > weight - mass:
            break
        organs, mass, layer = grown, newMass, layer + 1
    return organs, voxel, mass


def addLayer(organs, tissue, layerNumber):
    """Adds one voxel of tissue (organ number) under the skin of the trunk, arms and legs, in the plane across the body axis. Square and
    diamond neighbourhoods alternate with layerNumber, which keeps the layers round."""
    headStart = int(np.where(np.isin(organs, mandibleOrgans).any(axis=(1, 2)))[0].min())
    grown = np.pad(organs, ((0, 0), (1, 1), (1, 1)))
    body = grown > 0
    neighbourhood = np.zeros((3, 3, 3), dtype=bool)
    neighbourhood[1] = [[False, True, False], [True, True, True], [False, True, False]] if layerNumber % 2 else True
    newLayer = binary_dilation(body, neighbourhood) & ~body
    newLayer[headStart:] = False
    buriedSkin = np.isin(grown, (skinTrunk, skinTrunk + 1, skinTrunk + 2)) & (np.arange(len(grown)) < headStart)[:, None, None]
    grown[buriedSkin] = tissue
    grown[newLayer] = skinTrunk
    return grown


def tissueVolume(organs, trunkOrgan):
    """Number of voxels of a tissue in the trunk, arms and legs, whose organ numbers follow each other."""
    return int(np.isin(organs, (trunkOrgan, trunkOrgan + 1, trunkOrgan + 2)).sum())


def growMuscle(organs, voxel, voxelCount):
    """Turns voxelCount voxels of fat (residual tissue) of the trunk, arms and legs into muscle, those nearest to a muscle first. Only voxels
    nearer to the skin than that muscle are used, so the muscles grow outwards and the fat between the organs stays."""
    isMuscle, isFat = (np.isin(organs, (first, first + 1, first + 2)) for first in (muscleTrunk, residualTissueTrunk))
    muscleDistance, skinDistance = np.full(organs.shape, np.inf, dtype=np.float32), np.zeros(organs.shape, dtype=np.float32)
    isOutward = np.zeros(organs.shape, dtype=bool)
    for level in np.where(isMuscle.any(axis=(1, 2)))[0]:  # distances in the plane across the body axis (mm)
        skinDistance[level] = distance_transform_edt(organs[level] > 0, sampling=(voxel[1], voxel[0]))
        muscleDistance[level], (rows, columns) = distance_transform_edt(~isMuscle[level], sampling=(voxel[1], voxel[0]), return_indices=True)
        isOutward[level] = skinDistance[level] < skinDistance[level][rows, columns]
    candidates = np.flatnonzero(isFat & isOutward)
    if len(candidates) < voxelCount:
        raise ValueError("There is not enough fat outside the muscles for this weight")
    chosen = candidates[np.argsort(muscleDistance.ravel()[candidates], kind="stable")[:voxelCount]]
    grown = organs.copy()
    grown.ravel()[chosen] -= residualTissueTrunk - muscleTrunk
    return grown


def writeBody(outputFile, sex, organs, voxel):
    """Writes the body for bodyDose.cc: a text header (voxel counts and sizes, then organ number, density and the mass fractions of 13
    elements for every organ present) and, in a second file ending in .raw, one byte per voxel."""
    _, table = readReference(sex)
    code = referenceBodies[sex]["code"]
    media = {}
    for line in (referenceFolder / code / f"{code}_media.dat").read_text(errors="replace").splitlines():
        fields = line.split()
        if len(fields) > 13 and fields[0].isdigit() and not fields[1].isdigit():
            media[int(fields[0])] = [float(value) for value in fields[-13:]]
    present = [organ for organ in np.unique(organs) if organ > 0]
    with open(outputFile, "w") as header:
        header.write(f"{organs.shape[2]} {organs.shape[1]} {organs.shape[0]} {voxel[0]} {voxel[1]} {voxel[2]} {len(present)}\n")
        for organ in present:
            medium, density = table[organ]
            header.write(f"{organ} {density} " + " ".join(map(str, media[medium])) + "\n")
    organs.astype(np.uint8).tofile(str(outputFile) + ".raw")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sex", choices=referenceBodies)
    parser.add_argument("height", type=float)
    parser.add_argument("weight", type=float)
    parser.add_argument("method", choices=["girth", "fat", "muscle", "muscleLayer"])
    parser.add_argument("output")
    arguments = parser.parse_args()
    organs, voxel, mass = buildBody(arguments.sex, arguments.height, arguments.weight, arguments.method)
    writeBody(arguments.output, arguments.sex, organs, voxel)
    print(f"{arguments.sex}, {arguments.height:.0f} cm, {mass:.1f} kg, {arguments.method}")
