"""Dose rates from solar energetic particles: a proton spectrum from the GOES satellites folded with the atmospheric dose
responses of the MAIRE+ model (Hands et al. 2022, https://doi.org/10.1029/2022SW003155)."""
from dataclasses import dataclass
from functools import lru_cache

import numpy as np
import pandas as pd
from scipy.optimize import brentq

from .galacticDose import kilometresPerFoot
from .neutronMonitor import modulationFromCounts, solarIncrease
from .paths import solarProtonResponseFile

protonMass = 0.93827209  # GeV, rest energy of the proton (Particle Data Group, https://pdg.lbl.gov)
energyBinEdges = 10.0 ** (0.1 * np.arange(51) + 1.0)  # MeV, edges of the 50 primary energy bins of the response files
# Altitudes (km) of the 137 rows of the response files, from calculate_altitude_layer_params in responseFileParameters.py
responseAltitudes = np.concatenate([0.025 + 0.05 * np.arange(21), 1.15 + 0.1 * np.arange(40), 5.3 + 0.2 * np.arange(50),
                                    16.5 + 1.0 * np.arange(23), [40.5, 62.5, 97.5]])
channel201Energy = np.sqrt(160.0 * 242.0)  # MeV, geometric centre of the GOES channel P9
channel334Energy = np.sqrt(276.0 * 404.0)  # MeV, geometric centre of the GOES channel P10
integralThreshold = 500.0                  # MeV, lower edge of the highest GOES integral channel
spectralIndexRange = (1.5, 15.0)  # Placeholder: search range that contains the rigidity indices fitted to ground-level events
ouluCutoffRigidity = 0.6  # GV, effective cutoff in November 2025 (Mishev et al. 2026, table 1, key mishev2026)
smallestIncrease = 0.01  # Placeholder: increase of the Oulu monitor that stands out from its hourly variations
detectionThreshold = 5.0  # Placeholder: excess, in standard deviations of the hourly quiet-time flux, that counts as an event


def rigidityOf(energy):
    """Rigidity (GV) of a proton of the given kinetic energy (MeV): sqrt(E² + 2 E m), with E in GeV and m the proton rest energy."""
    energyInGev = np.asarray(energy, dtype=float) / 1000.0
    return np.sqrt(energyInGev**2 + 2.0 * energyInGev * protonMass)


@dataclass(frozen=True)
class SolarProtonSpectrum:
    """Isotropic proton spectrum, a power law in rigidity that steepens at a break: J(R) = A R^(-γ) below R_b, and
    J(R) = A R_b^(-γ) (R / R_b)^(-γ₂) above, where
      - J is the differential flux in rigidity, protons per (cm² s sr GV), and R the rigidity (GV),
      - amplitude A is the flux that the lower part has at 1 GV, in the units of J,
      - spectralIndex γ and highIndex γ₂ are the steepness below and above the break (dimensionless),
      - breakRigidity R_b is the break (GV). Without a highIndex the spectrum is a single power law."""
    amplitude: float
    spectralIndex: float
    breakRigidity: float = np.inf
    highIndex: float | None = None

    def flux(self, rigidity):
        """Differential flux (protons per (cm² s sr GV)) at rigidities in GV."""
        rigidity = np.asarray(rigidity, dtype=float)
        lower = self.amplitude * rigidity**-self.spectralIndex
        if self.highIndex is None:
            return lower
        atBreak = self.amplitude * self.breakRigidity**-self.spectralIndex
        return np.where(rigidity < self.breakRigidity, lower, atBreak * (rigidity / self.breakRigidity) ** -self.highIndex)

    def integralFlux(self, rigidity):
        """Flux (protons per (cm² s sr)) above rigidities in GV."""
        rigidity = np.asarray(rigidity, dtype=float)
        if self.highIndex is None:
            return self.amplitude / (self.spectralIndex - 1.0) * rigidity ** (1.0 - self.spectralIndex)
        upper = np.maximum(rigidity, self.breakRigidity)
        atBreak = self.amplitude * self.breakRigidity**-self.spectralIndex
        above = atBreak * self.breakRigidity / (self.highIndex - 1.0) * (upper / self.breakRigidity) ** (1.0 - self.highIndex)
        start = np.minimum(rigidity, self.breakRigidity)
        exponent = 1.0 - self.spectralIndex
        if abs(exponent) < 1e-9:
            return above + self.amplitude * np.log(self.breakRigidity / start)
        return above + self.amplitude * (self.breakRigidity**exponent - start**exponent) / exponent


def fluxPerRigidity(fluxPerEnergy, energy):
    """Converts a proton flux per MeV to a flux per GV: it is multiplied by dE/dR = R / (E + m), in GeV per GV, and by 1000 MeV/GeV."""
    return fluxPerEnergy * 1000.0 * rigidityOf(energy) / (energy / 1000.0 + protonMass)


def fitSpectrum(flux201, flux334, integral500):
    """Spectrum through the background-subtracted GOES fluxes (units as in spaceWeather.goesProtons).

    It passes through the 334 MeV point and the flux above 500 MeV, because protons below about 400 MeV hardly reach flight
    altitudes; when there is no excess above 500 MeV, it passes through the 201 and 334 MeV points instead."""
    rigidity201, rigidity334, rigidity500 = rigidityOf(channel201Energy), rigidityOf(channel334Energy), rigidityOf(integralThreshold)
    differential334 = fluxPerRigidity(flux334, channel334Energy)
    if integral500 > 0:
        def integralExcess(spectralIndex):
            """Logarithm of the predicted over the measured flux above 500 MeV."""
            amplitude = differential334 * rigidity334**spectralIndex
            return np.log(amplitude * rigidity500 ** (1.0 - spectralIndex) / (spectralIndex - 1.0)) - np.log(integral500)
        lowest, highest = spectralIndexRange
        if integralExcess(lowest) <= 0:
            spectralIndex = lowest
        elif integralExcess(highest) >= 0:
            spectralIndex = highest
        else:
            spectralIndex = brentq(integralExcess, lowest, highest)
    else:
        differential201 = fluxPerRigidity(flux201, channel201Energy)
        spectralIndex = np.log(differential201 / differential334) / np.log(rigidity334 / rigidity201) if flux201 > 0 else spectralIndexRange[1]
        spectralIndex = float(np.clip(spectralIndex, *spectralIndexRange))
    return SolarProtonSpectrum(float(differential334 * rigidity334**spectralIndex), float(spectralIndex))


def fitSpectrumWithMonitor(flux334, integral500, monitorIncrease, modulation, steepestSoFar=0.0):
    """Spectrum with a break at the rigidity of 500 MeV protons, from three measurements: the flux at 334 MeV, the flux above 500 MeV (units
    of spaceWeather.goesProtons, background subtracted) and the relative increase of the Oulu neutron monitor, which responds
    to protons of several GeV. The flux above 500 MeV and the monitor fix the upper part, and the 334 MeV point the lower one.
    modulation is the modulation potential (MV) that sets the galactic count rate of the monitor. steepestSoFar is a lower bound for the
    index of the upper part, used when the increase is only an upper limit."""
    breakRigidity = float(rigidityOf(integralThreshold))

    lowest, highest = spectralIndexRange

    def spectrumWith(highIndex):
        """The spectrum through both satellite points with the given index above the break."""
        atBreak = integral500 * (highIndex - 1.0) / breakRigidity
        lowIndex = np.log(fluxPerRigidity(flux334, channel334Energy) / atBreak) / np.log(breakRigidity / rigidityOf(channel334Energy))
        lowIndex = float(np.clip(lowIndex, 0.0, highest))
        return SolarProtonSpectrum(float(atBreak * breakRigidity**lowIndex), lowIndex, breakRigidity, float(highIndex))

    def increaseExcess(highIndex):
        """Predicted minus measured increase of the monitor (dimensionless)."""
        return solarIncrease(spectrumWith(highIndex), modulation, ouluCutoffRigidity) - monitorIncrease
    if increaseExcess(lowest) <= 0:
        highIndex = lowest
    elif increaseExcess(highest) >= 0:
        highIndex = highest
    else:
        highIndex = brentq(increaseExcess, lowest, highest)
    return spectrumWith(max(highIndex, steepestSoFar))


def eventHours(protonTable):
    """Background-subtracted fluxes of the hours that belong to a solar particle event (DataFrame like protonTable; empty when quiet).

    The background of a channel is its median over the table, and its scatter 1.4826 times the median absolute deviation (the
    standard deviation for normal noise). An hour belongs to an event when the 334 MeV channel exceeds its background by
    detectionThreshold standard deviations. Fluxes above 500 MeV below the same threshold are taken as zero."""
    background = protonTable.median()
    scatter = 1.4826 * (protonTable - background).abs().median()
    excess = protonTable - background
    excess = excess[excess["flux334"] > detectionThreshold * scatter["flux334"]].copy()
    excess["integral500"] = excess["integral500"].where(excess["integral500"] > detectionThreshold * scatter["integral500"], 0.0)
    return excess


def hourlySpectra(events, monitorCounts=None, surveyCountRate=None):
    """Dictionary from each hour of an event (rows of eventHours) to its spectrum.

    monitorCounts are the hourly counts of the Oulu monitor (Series, counts/s), including the day before the event, and surveyCountRate their
    mean in the solar minimum of 1996-1997. The increase is taken over the mean of the 24 hours before the event. When it is below
    smallestIncrease, that value is an upper limit, and the upper part is at least as steep as in the last hour with a measured increase,
    because the spectra of solar events soften with time. Hours without an excess above 500 MeV, or without
    monitorCounts, get the single power law through the satellite channels."""
    spectra = {}
    if len(events) and monitorCounts is not None:
        baseline = monitorCounts[(monitorCounts.index < events.index[0]) & (monitorCounts.index >= events.index[0] - pd.Timedelta(hours=24))].mean()
        modulation = modulationFromCounts(baseline / surveyCountRate)
    lastMeasuredIndex = 0.0
    for hour, excess in events.iterrows():
        if monitorCounts is not None and excess["integral500"] > 0 and hour in monitorCounts.index:
            increase = monitorCounts[hour] / baseline - 1.0
            isMeasured = increase > smallestIncrease
            spectra[hour] = fitSpectrumWithMonitor(excess["flux334"], excess["integral500"], max(increase, smallestIncrease), modulation,
                                                   0.0 if isMeasured else lastMeasuredIndex)
            if isMeasured:
                lastMeasuredIndex = spectra[hour].highIndex
        else:
            spectra[hour] = fitSpectrum(excess["flux201"], excess["flux334"], excess["integral500"])
    return spectra


@lru_cache(maxsize=1)
def protonDoseResponse():
    """Effective dose rate (µSv/h) per unit flux entering the atmosphere (protons per cm² and s), [altitude row][primary energy bin]."""
    response = np.loadtxt(solarProtonResponseFile)
    if response.shape != (len(responseAltitudes), len(energyBinEdges) - 1):
        raise ValueError("The MAIRE+ response file has an unexpected shape")
    return response


def solarDoseRate(spectrum, cutoffRigidity, altitude):
    """Effective dose rate (µSv/h) from solar protons at one location: Ė = Σ_k π · Φ_k · D_k(h), where
      - Φ_k is the flux of the spectrum in primary energy bin k, above the cutoff rigidity (protons per cm², s and sr),
      - π (sr) turns the isotropic flux into the number of protons that cross a horizontal square centimetre per second,
      - D_k(h) is the MAIRE+ dose response of bin k at the altitude h, linear between its tabulated altitudes (µSv/h per proton/(cm² s)).
    cutoffRigidity is the vertical cutoff (GV) and altitude the pressure altitude (feet)."""
    binRigidities = np.maximum(rigidityOf(energyBinEdges), cutoffRigidity)
    integralFlux = spectrum.integralFlux(binRigidities)
    binFlux = integralFlux[:-1] - integralFlux[1:]
    altitudeKilometres = np.clip(altitude * kilometresPerFoot, responseAltitudes[0], responseAltitudes[-1])
    upperRow = int(np.clip(np.searchsorted(responseAltitudes, altitudeKilometres), 1, len(responseAltitudes) - 1))
    weight = (altitudeKilometres - responseAltitudes[upperRow - 1]) / (responseAltitudes[upperRow] - responseAltitudes[upperRow - 1])
    response = (1 - weight) * protonDoseResponse()[upperRow - 1] + weight * protonDoseResponse()[upperRow]
    return float(np.pi * np.sum(binFlux * response))
