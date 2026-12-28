"""The person: what changes the dose from one crew member to another."""
from dataclasses import dataclass
from functools import lru_cache

import numpy as np
import pandas as pd

from .paths import repositoryFolder

# Weighted dose rates of the female and male reference bodies of ICRP Publication 110 at 35 000 ft and mid-latitude (µSv/h; Geant4 simulations
# of bodySize/, 200 000 particles per body, statistical uncertainties 0.027 and 0.036), and their mean, the effective dose rate.
femaleDoseRate, maleDoseRate = 4.106, 4.044
sexAveragedDoseRate = (femaleDoseRate + maleDoseRate) / 2
sexFactors = {"female": femaleDoseRate / sexAveragedDoseRate, "male": maleDoseRate / sexAveragedDoseRate}
referenceSizes = {"female": (163.0, 60.0), "male": (176.0, 73.0)}  # height (cm) and mass (kg), ICRP Publication 110
simulatedSizeRange = (0.79, 1.83)  # mass over height relative to the reference body, extremes of the simulated female and male bodies
possibleHeights, possibleWeights = (120.0, 230.0), (30.0, 250.0)  # Placeholder: cm and kg, limits that only catch typing errors


@lru_cache(maxsize=1)
def sizeExponents():
    """Size exponents and their statistical uncertainties for weight added as frame, fat or muscle (bodySize/fitBodySize.py)."""
    table = pd.read_csv(repositoryFolder / "data" / "bodySizeFactors.csv", index_col="kind")
    return {kind: (row["exponent"], row["uncertainty"]) for kind, row in table.iterrows()}


@lru_cache(maxsize=1)
def bodyParticleEffects():
    """Size exponents of the dose from each kind of particle, for weight added as fat or muscle, with their statistical
    uncertainties, in the cockpit spectrum at mid-latitudes (bodySize/studyShielding.py): a list of dictionaries with particle, share (of the dose of
    the reference man), fat, fatUncertainty, muscle and muscleUncertainty (None when not simulated). Neutrons are followed by their energy bands when those have been simulated."""
    rows = []
    for fileName in ("bodyParticleEffects.csv", "neutronEnergyEffects.csv"):
        file = repositoryFolder / "data" / fileName
        if file.exists():
            table = pd.read_csv(file).query("spectrum == 'midLatitude'")
            rows += [{key: None if pd.isna(value) else value for key, value in row.items() if key != "spectrum"} for row in table.to_dict("records")]
    return rows


@dataclass(frozen=True)
class Pilot:
    """A crew member. sex is 'female', 'male' or None, height is in cm and weight in kg (both or neither, and with the sex). They only
    give a second, personal estimate: the effective dose is defined for the reference bodies. pregnant selects the dose limit of the
    unborn child in the report."""
    sex: str | None = None
    pregnant: bool = False
    height: float | None = None
    weight: float | None = None

    def __post_init__(self):
        """Refuses incomplete or impossible descriptions of a person."""
        if self.sex not in (None, "female", "male"):
            raise ValueError("sex must be 'female', 'male' or left out")
        if (self.height is None) != (self.weight is None):
            raise ValueError("Give both the height and the weight, or neither")
        if self.height is not None:
            if self.sex is None:
                raise ValueError("The height and weight need the sex, because each sex has its own reference body")
            if not possibleHeights[0] <= self.height <= possibleHeights[1] or not possibleWeights[0] <= self.weight <= possibleWeights[1]:
                raise ValueError("The height must be in cm and the weight in kg")

    @property
    def sexFactor(self):
        """Ratio of the sex-specific dose to the effective dose (dimensionless), or None when the sex is not given."""
        return sexFactors.get(self.sex)

    @property
    def relativeSize(self):
        """Mass over height relative to the reference body of the same sex (dimensionless), or None without height and weight."""
        if self.height is None:
            return None
        referenceHeight, referenceWeight = referenceSizes[self.sex]
        return (self.weight / self.height) / (referenceWeight / referenceHeight)

    @property
    def sizeFactor(self):
        """Ratio of the dose of this body to that of the reference body of the same sex, and its uncertainty: f = r^q, where
          - r is the relative size,
          - q is the size exponent. Above the reference size it is the middle between the exponents for fat and frame, because height and
            weight do not tell them apart, and half their difference is part of the uncertainty. Below it is the frame exponent.
        Returns None without height and weight."""
        if self.relativeSize is None:
            return None
        (frameExponent, frameUncertainty), (fatExponent, fatUncertainty) = sizeExponents()["frame"], sizeExponents()["fat"]
        if self.relativeSize > 1:
            exponent = (frameExponent + fatExponent) / 2
            uncertainty = np.sqrt((frameUncertainty**2 + fatUncertainty**2) / 4 + ((frameExponent - fatExponent) / 2) ** 2)
        else:
            exponent, uncertainty = frameExponent, frameUncertainty
        factor = self.relativeSize**exponent
        return float(factor), float(factor * abs(np.log(self.relativeSize)) * uncertainty)

    @property
    def isOutsideSimulatedSizes(self):
        """Whether the size factor extrapolates beyond the simulated bodies."""
        return self.relativeSize is not None and not simulatedSizeRange[0] <= self.relativeSize <= simulatedSizeRange[1]

    def weightChangeEffect(self, tissue, addedWeight):
        """Relative change of the dose, and its statistical uncertainty, when addedWeight (kg) of 'fat' or 'muscle' is added under the
        skin at the same height: ((m + Δm) / m)^q - 1, with the exponent q of that tissue and the weight m."""
        return self.powerLawChange(*sizeExponents()[tissue], addedWeight)

    def powerLawChange(self, exponent, uncertainty, addedWeight):
        """Relative change ((m + Δm) / m)^q - 1 and its uncertainty, for an exponent q with its uncertainty and an added weight Δm (kg)."""
        ratio = (self.weight + addedWeight) / self.weight
        return float(ratio**exponent - 1), float(abs(np.log(ratio)) * uncertainty * ratio**exponent)

    def particleChanges(self, addedWeight):
        """Relative change of the dose from each kind of particle when addedWeight (kg) of fat or muscle is added: a list of dictionaries with
        particle, and for each simulated tissue the change and its statistical uncertainty."""
        return [{"particle": row["particle"], **{tissue: self.powerLawChange(row[tissue], row[f"{tissue}Uncertainty"], addedWeight) for tissue in ("fat", "muscle") if row.get(tissue) is not None}}
                for row in bodyParticleEffects()]
