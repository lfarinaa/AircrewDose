"""Draws the figures of the solar and body size studies from their saved tables. Usage: python figures.py [solarCycle] [storms] [bodySize]"""
import sys
from datetime import datetime
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

studyFolder = Path(__file__).resolve().parent
repositoryFolder = studyFolder.parent
sys.path.insert(0, str(repositoryFolder / "src"))
sys.path.insert(0, str(repositoryFolder / "bodySize"))
from aircrewdose import assumedFlightPath  # noqa: E402
from aircrewdose.calculator import quietFieldDoses  # noqa: E402
from aircrewdose.galacticDose import cockpitGeometry, defaultAircraftMass  # noqa: E402
from aircrewdose.geomagnetism import quietCutoffRigidity  # noqa: E402
from aircrewdose.pilot import Pilot  # noqa: E402
from aircrewdose.plotStyle import bodyKindStyles, figureSettings, galacticStyle, solarStyle  # noqa: E402
from aircrewdose.spaceWeather import dailyWIndexTable  # noqa: E402

figureFolder = repositoryFolder / "docs" / "figures"
shownRoute = ("LHR", "JFK")
plt.rcParams.update(figureSettings)


def drawSolarCycle():
    """Galactic dose of the shown route for every day since 1996, with the averages of the solar cycle."""
    path = assumedFlightPath(*shownRoute, datetime(2026, 1, 15, 10))
    wIndexGrid = np.linspace(-10, 220, 12)  # MV, covers the daily values since 1996
    quietCutoff = quietCutoffRigidity(path.latitude, path.longitude, 2026.0)
    doseGrid = quietFieldDoses(path, quietCutoff, cockpitGeometry(defaultAircraftMass), wIndexGrid)
    wIndexSeries = dailyWIndexTable()["1996":]
    levels = pd.read_csv(studyFolder / "solarCycle.csv").query("route == 'LHR-JFK'").set_index("level")["galacticDose"]
    figure, axes = plt.subplots(figsize=(9, 4))
    axes.plot(wIndexSeries.index, np.interp(wIndexSeries, wIndexGrid, doseGrid), linewidth=1.0, **galacticStyle)
    for level, label in (("solar minimum", "solar minimum"), ("reference", "two-cycle average"), ("solar maximum", "solar maximum")):
        axes.axhline(levels[level], color="black", linestyle="--", linewidth=1.6)
        axes.annotate(f"{label}: {levels[level]:.1f} µSv", (1.01, levels[level]), xycoords=("axes fraction", "data"), va="center", fontsize=9)
    axes.annotate("19 to 21 January 2026", (pd.Timestamp("2026-01-20"), np.interp(wIndexSeries["2026-01-20"], wIndexGrid, doseGrid)), xytext=(-150, -2),
                  textcoords="offset points", fontsize=9, arrowprops={"arrowstyle": "-", "linewidth": 0.8})
    axes.set(ylabel="Galactic effective dose (µSv)", xlabel="Day of departure", ylim=(0, 32), xlim=(wIndexSeries.index[0], wIndexSeries.index[-1]))
    axes.text(0.02, 0.05, "London to New York", transform=axes.transAxes, fontweight="bold")
    figure.savefig(figureFolder / "solarCycle.png", bbox_inches="tight")


def drawStorms():
    """Galactic and solar dose of the shown route by take-off time through the two storms."""
    doses = pd.read_csv(studyFolder / "stormFlights.csv", parse_dates=["takeOff"]).query("route == 'LHR-JFK'")
    average = pd.read_csv(studyFolder / "solarCycle.csv").query("route == 'LHR-JFK' and level == 'reference'")["galacticDose"].item()
    figure, allAxes = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
    for axes, (storm, table) in zip(allAxes, doses.groupby("storm", sort=False)):
        halfStep = pd.Timedelta(hours=1.5)  # flights take off every three hours
        edges = [*(table["takeOff"] - halfStep), table["takeOff"].iloc[-1] + halfStep]
        total = table["galacticDose"] + table["solarDose"]
        axes.stairs(total, edges, baseline=None, color="black", linewidth=3.2, label="total")
        axes.stairs(table["galacticDose"], edges, baseline=None, linewidth=2.2, linestyle=(0, (4, 2)), label="galactic cosmic rays", **galacticStyle)
        axes.stairs(table["solarDose"], edges, baseline=None, linewidth=2.4, label="solar particles", **solarStyle)
        axes.axhline(average, color="gray", linestyle=":", linewidth=1.8, label="two-cycle average")
        axes.set_xlim(edges[0], edges[-1])
        axes.xaxis.set_major_locator(mdates.DayLocator())
        axes.xaxis.set_minor_locator(mdates.HourLocator(byhour=(6, 12, 18)))
        axes.xaxis.set_major_formatter(mdates.DateFormatter("%-d %b"))
        axes.set_xlabel("Take-off (UTC)")
        axes.text(0.03, 0.94, storm, transform=axes.transAxes, va="top", fontweight="bold")
    allAxes[0].set(ylabel="Effective dose, London to New York (µSv)", ylim=(0, 42))
    allAxes[1].legend(loc="upper right", fontsize=10)
    figure.tight_layout(w_pad=0.6)
    figure.savefig(figureFolder / "storms.png", bbox_inches="tight")


def drawSizeCurves(axes):
    """Draws the dose of the simulated bodies relative to the reference body, against their relative size, with the fitted power laws."""
    import fitBodySize
    from buildBody import referenceBodies
    table = pd.read_csv(repositoryFolder / "bodySize" / "bodyDoses.sizes.csv")
    exponents = pd.read_csv(repositoryFolder / "data" / "bodySizeFactors.csv", index_col="kind")
    size = table["mass"] / table["height"] / table["sex"].map(lambda sex: referenceBodies[sex]["mass"] / referenceBodies[sex]["height"])
    labels = {"frame": "whole body scaled", "fat": "fat under the skin", "muscle": "muscle under the skin"}
    for kind, methods in fitBodySize.kinds.items():
        style, isKind = bodyKindStyles[kind], table["method"].isin(methods)
        for sex, face in (("male", style["color"]), ("female", "white")):
            chosen = isKind & (table["sex"] == sex)
            axes.errorbar(size[chosen], 100 * (table["ratio"][chosen] - 1), 100 * table["ratioUncertainty"][chosen], linestyle="none", marker=style["marker"], markersize=8,
                          color=style["color"], markerfacecolor=face, markeredgewidth=1.8, linewidth=1.8, capsize=3)
        sizes = np.linspace(size[isKind].min() if kind == "frame" else 1.0, size[isKind].max(), 50)
        axes.plot(sizes, 100 * (sizes ** exponents.loc[kind, "exponent"] - 1), color=style["color"], linestyle=style["linestyle"], linewidth=2.6, label=labels[kind])
    axes.axhline(0, color="black", linewidth=1.2)
    axes.set(xlabel="Weight over height, relative to the reference body", ylabel="Change of the dose (%)", ylim=(-8, 7))
    axes.text(0.03, 0.05, "filled: male, open: female", transform=axes.transAxes, fontsize=10)
    axes.legend(fontsize=10)


def drawParticleChanges(axes):
    """Draws the change of the dose from each particle that enters a body of 80 kg when it gains 5 kg of fat or of muscle at the same height."""
    labels = {"neutronsBelow1": "neutrons below 1 MeV", "neutrons1To20": "neutrons 1 to 20 MeV", "neutrons20To200": "neutrons 20 to 200 MeV", "neutronsAbove200": "neutrons above 200 MeV",
              "neutrons": "all neutrons", "protons": "protons", "electrons": "electrons and positrons", "muons": "muons", "photons": "photons", "all": "all particles"}
    changes = {row["particle"]: row for row in Pilot(sex="male", height=180, weight=80).particleChanges(5)}  # an example of a body and of a gain in weight
    positions = np.arange(len(labels))[::-1]
    for tissue, shift in (("fat", 0.16), ("muscle", -0.16)):
        style = bodyKindStyles[tissue]
        change, uncertainty = 100 * np.array([changes[name][tissue] for name in labels]).T
        axes.errorbar(change, positions + shift, xerr=uncertainty, linestyle="none", marker=style["marker"], markersize=8, color=style["color"], linewidth=2.2, capsize=3, label=f"5 kg more {tissue}")
    axes.axvline(0, color="black", linewidth=1.2)
    axes.set_yticks(positions, labels.values())
    axes.tick_params(axis="y", which="minor", left=False, right=False)
    axes.set(xlabel="Change of the dose from this particle (%)", ylim=(-0.7, len(labels) - 0.3))
    axes.legend(fontsize=10, loc="lower right")


def drawBodySize():
    """Dose against body size, and its change with more fat or muscle for each particle, at 35 000 ft and middle latitudes."""
    figure, (sizeAxes, particleAxes) = plt.subplots(1, 2, figsize=(13, 5), layout="constrained")
    drawSizeCurves(sizeAxes)
    drawParticleChanges(particleAxes)
    figure.savefig(figureFolder / "bodySize.png", bbox_inches="tight")


if __name__ == "__main__":
    figureFolder.mkdir(parents=True, exist_ok=True)
    drawings = {"solarCycle": drawSolarCycle, "storms": drawStorms, "bodySize": drawBodySize}
    for name in sys.argv[1:] or drawings:
        drawings[name]()
        print(figureFolder / f"{name}.png")
