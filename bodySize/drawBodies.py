"""Draws the simulated bodies in three dimensions from the voxel files that bodyDose.cc reads, and writes docs/figures/bodies.png.

Every body is turned about its axis and seen from the front along parallel rays. The surface of each group of organs is where its smoothed occupancy (the
share of the neighbourhood that belongs to the group) first exceeds a threshold along a ray. The skin and the ribs are drawn translucent over the organs. The lower row shows the
voxels of one slice at the height of the kidneys, without smoothing. The bodies come from ICRP Publication 110 (key icrp110)."""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgb
from matplotlib.patches import Patch
from scipy.ndimage import gaussian_filter

from runSimulations import outputFolder

repositoryFolder = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(repositoryFolder / "src"))
from aircrewdose.plotStyle import figureSettings  # noqa: E402

shownBodies = {"female.reference": "Reference woman\n163 cm, 60 kg", "male.reference": "Reference man\n176 cm, 73 kg", "male.fat100": "Man with more fat\n176 cm, 99 kg",
               "male.muscular100": "Man with more muscle\n176 cm, 102 kg"}  # the weights are those of the simulated bodies (bodyDoses.sizes.csv)
pixelSize = 2.0  # mm, of the picture and along the rays
turnAngle = np.radians(22)  # turn of the body about its axis, chosen for a clear view
lightDirection = np.array([-0.45, -0.75, 0.48])  # from the body towards the lamp, in the axes of the picture (right, depth, up)
kidneys = (89, 90, 91, 92, 93, 94)
# Group: (colour, opacity, organ numbers of AM_organs.dat); bones include their spongiosa and marrow
organGroups = {"bones": ("#D8CDB4", 1.0, [*range(13, 43), *range(45, 55), 128]), "ribs and sternum": ("#D8CDB4", 0.45, [43, 44, 55, 56]), "brain": ("#B58A93", 1.0, [61]),
               "lungs": ("#8FA9B8", 1.0, range(96, 100)), "heart": ("#8C3B3B", 1.0, [87, 88]), "liver": ("#7A4A3A", 1.0, [95]), "stomach": ("#B9925A", 1.0, [72, 73]),
               "intestines": ("#C2A07E", 1.0, range(74, 87)), "kidneys and spleen": ("#6B4C6E", 1.0, [*kidneys, 127]), "bladder": ("#5F8A7A", 1.0, [137, 138])}
skinColour, skinOpacity = "#C9A68C", 0.2
# Tissue of the slices: (colour, organ numbers); all other organs are drawn as "organs"
sliceTissues = {"fat": ("#E3C878", range(116, 120)), "muscle": ("#9C4A48", range(106, 110)), "bone": ("#F4EEDD", [*range(13, 57)]), "skin": ("#6E4B3A", range(122, 126))}
sliceOrganColour = "#6F8796"


def readBody(name):
    """Organ numbers [z][y][x] of a body written by buildBody.py, from the toes up and from the front to the back, and its voxel sizes (mm)."""
    header = (outputFolder / f"{name}.body").read_text().split("\n", 1)[0].split()
    shape, voxel = [int(value) for value in header[:3]], np.array(header[3:6], dtype=float)
    return np.fromfile(outputFolder / f"{name}.body.raw", dtype=np.uint8).reshape(shape[::-1]), voxel


def turnBody(organs, voxel):
    """Organ numbers [z][depth][right] on a grid of pixelSize across the axis, after the turn about the axis; the slices along the axis are kept."""
    halfWidth = 0.5 * np.hypot(organs.shape[1] * voxel[1], organs.shape[2] * voxel[0])
    axis = np.arange(-halfWidth, halfWidth, pixelSize)
    depth, right = np.meshgrid(axis, axis, indexing="ij")
    column = np.round((np.cos(turnAngle) * right + np.sin(turnAngle) * depth) / voxel[0] + organs.shape[2] / 2).astype(int)
    row = np.round((-np.sin(turnAngle) * right + np.cos(turnAngle) * depth) / voxel[1] + organs.shape[1] / 2).astype(int)
    inside = (column >= 0) & (column < organs.shape[2]) & (row >= 0) & (row < organs.shape[1])
    turned = np.zeros((len(organs), *depth.shape), dtype=np.uint8)
    turned[:, inside] = organs[:, row[inside], column[inside]]
    return turned


def surface(selected, sliceThickness, threshold=0.4):
    """Depth (pixels, infinite where nothing is hit) and unit normals [up][right][3] of the surface of the selected voxels, seen along the depth axis."""
    margin = 6  # voxels around the selection, more than the smoothing reaches
    box = tuple(slice(max(0, used[0] - margin), used[-1] + margin + 1) for used in (np.where(selected.any(axis=others))[0] for others in ((1, 2), (0, 2), (0, 1))))
    scale = sliceThickness / pixelSize
    size = round(selected.shape[0] * scale), selected.shape[2]
    depths, normals = np.full(size, np.inf), np.zeros((*size, 3))
    boxDepths, boxNormals = surfaceInBox(selected[box], scale, threshold)
    bottom = round(box[0].start * scale)
    place = slice(bottom, min(bottom + boxDepths.shape[0], size[0])), box[2]
    depths[place], normals[place] = (boxDepths + box[1].start)[:size[0] - bottom], boxNormals[:size[0] - bottom]
    return depths, normals


def surfaceInBox(selected, scale, threshold):
    """The surface of the voxels in a box around them (see surface); scale is the thickness of the slices over pixelSize."""
    padded = np.pad(selected, ((1, 1), (0, 0), (0, 0)), mode="edge").astype(np.float32)
    heights = (np.arange(round(len(selected) * scale)) + 0.5) / scale + 0.5  # centres of the rows of the picture, in padded slices
    lower = np.floor(heights).astype(int)
    share = (heights - lower)[:, None, None].astype(np.float32)
    occupancy = gaussian_filter((1 - share) * padded[lower] + share * padded[np.minimum(lower + 1, len(padded) - 1)], (1.6, 1.1, 1.1), truncate=3)
    solid = occupancy > threshold
    isHit, firstDepth = solid.any(axis=1), solid.argmax(axis=1)
    up, right = np.indices(isHit.shape)
    gradient = []
    for axis, shift in ((2, (0, 0, 2)), (1, (0, 2, 0)), (0, (2, 0, 0))):  # right, depth, up
        ahead, behind = [tuple(np.clip(position + sign * step, 0, size - 1) for position, step, size in zip((up, firstDepth, right), shift, occupancy.shape)) for sign in (1, -1)]
        gradient.append(occupancy[behind] - occupancy[ahead])
    normals = np.stack(gradient, axis=-1)
    normals /= np.maximum(np.linalg.norm(normals, axis=-1, keepdims=True), 1e-6)
    return np.where(isHit, firstDepth, np.inf), normals


def shade(colour, normals):
    """Colour [up][right][3] of a matt surface under one lamp and diffuse light."""
    light = np.clip(normals @ (lightDirection / np.linalg.norm(lightDirection)), 0, 1)
    return np.clip(np.array(to_rgb(colour)) * (0.42 + 0.68 * light[..., None]), 0, 1)


def drawBody(name):
    """Picture [up][right][3] of one body on a white background, its slice at the height of the kidneys (organ numbers) and the voxel sizes (mm)."""
    organs, voxel = readBody(name)
    turned = turnBody(organs, voxel)
    layers = [(*surface(np.isin(turned, list(numbers)), voxel[2]), colour, opacity) for colour, opacity, numbers in organGroups.values()]
    depths = np.stack([layer[0] for layer in layers])
    picture = np.ones((*depths.shape[1:], 3))
    order = np.argsort(-depths, axis=0)  # from the back to the front
    for rank in range(len(layers)):
        for index, (depth, normals, colour, opacity) in enumerate(layers):
            chosen = (order[rank] == index) & np.isfinite(depth)
            picture[chosen] = (1 - opacity) * picture[chosen] + opacity * shade(colour, normals)[chosen]
    skinDepth, normals = surface(turned > 0, voxel[2])
    isBody = np.isfinite(skinDepth)
    grazing = 1 - np.abs(normals[..., 1])  # 0 where the surface faces the viewer, 1 at the outline
    opacity = (skinOpacity + (0.9 - skinOpacity) * grazing**2.2)[isBody][:, None]
    picture[isBody] = (1 - opacity) * picture[isBody] + opacity * shade(skinColour, normals)[isBody]
    kidneySlice = int(np.where(np.isin(organs, kidneys))[0].mean())
    return picture, organs[kidneySlice], voxel


def colourSlice(organs):
    """Colours [y][x][3] of the voxels of one slice."""
    picture = np.ones((*organs.shape, 3))
    picture[organs > 0] = to_rgb(sliceOrganColour)
    for colour, numbers in sliceTissues.values():
        picture[np.isin(organs, list(numbers))] = to_rgb(colour)
    return picture


def main():
    """Draws all the bodies at one scale, with their slices below."""
    plt.rcParams.update(figureSettings)
    with ProcessPoolExecutor(3) as executor:  # three at a time, for the memory
        drawings = dict(zip(shownBodies, executor.map(drawBody, shownBodies)))
    figure, axes = plt.subplots(2, len(shownBodies), figsize=(13, 12.6), height_ratios=(5.2, 1), layout="constrained")
    halfWidth, sliceHalfHeight = 330, 150  # mm, half the size of the panels
    for (name, title), bodyAxes, sliceAxes in zip(shownBodies.items(), *axes):
        picture, kidneySlice, voxel = drawings[name]
        width, height = picture.shape[1] * pixelSize, picture.shape[0] * pixelSize
        bodyAxes.imshow(picture, origin="lower", extent=(-width / 2, width / 2, 0, height), interpolation="bilinear")
        bodyAxes.set(xlim=(-halfWidth, halfWidth), ylim=(-15, 1800))
        bodyAxes.set_title(title, fontsize=13)
        size = kidneySlice.shape[1] * voxel[0], kidneySlice.shape[0] * voxel[1]
        sliceAxes.imshow(colourSlice(kidneySlice), extent=(-size[0] / 2, size[0] / 2, size[1] / 2, -size[1] / 2), interpolation="nearest")
        sliceAxes.set(xlim=(-halfWidth, halfWidth), ylim=(sliceHalfHeight, -sliceHalfHeight))
        for panel in (bodyAxes, sliceAxes):
            panel.set_axis_off()
    axes[0][0].plot([-300, -300], [0, 500], color="black", linewidth=3)
    axes[0][0].text(-285, 250, "50 cm", rotation=90, va="center", fontsize=11)
    axes[1][0].plot([-300, -200], [140, 140], color="black", linewidth=3)
    axes[1][0].text(-250, 130, "10 cm", ha="center", va="bottom", fontsize=11)
    bodyLegend = [Patch(color=colour, label=group) for group, (colour, _, _) in organGroups.items() if group != "ribs and sternum"]
    sliceLegend = [Patch(facecolor=colour, edgecolor="gray", label=tissue) for tissue, (colour, _) in sliceTissues.items()] + [Patch(color=sliceOrganColour, label="organs")]
    figure.legend(handles=bodyLegend, loc="outside upper center", ncols=len(bodyLegend), frameon=False, fontsize=11, handlelength=1.2, columnspacing=1.2)
    figure.legend(handles=sliceLegend, loc="outside lower center", ncols=len(sliceLegend), frameon=False, fontsize=11, title="Slice at the height of the kidneys", handlelength=1.2)
    output = repositoryFolder / "docs" / "figures" / "bodies.png"
    figure.savefig(output, dpi=130, facecolor="white")
    print(output)


if __name__ == "__main__":
    main()
