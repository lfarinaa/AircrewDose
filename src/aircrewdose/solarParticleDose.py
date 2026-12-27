"""Dose rates from solar energetic particles: a proton spectrum from the GOES satellites folded with the atmospheric dose
responses of the MAIRE+ model (Hands et al. 2022, https://doi.org/10.1029/2022SW003155)."""
from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy.optimize import brentq

from .galacticDose import kilometresPerFoot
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
detectionThreshold = 5.0  # Placeholder: excess, in standard deviations of the hourly quiet-time flux, that counts as an event


def rigidityOf(energy):
    """Rigidity (GV) of a proton of the given kinetic energy (MeV): sqrt(E² + 2 E m), with E in GeV and m the proton rest energy."""
    energyInGev = np.asarray(energy, dtype=float) / 1000.0
    return np.sqrt(energyInGev**2 + 2.0 * energyInGev * protonMass)


@dataclass(frozen=True)
class SolarProtonSpectrum:
    """Isotropic proton spectrum J(R) = A R^(-γ), where
      - J is the differential flux in rigidity, protons per (cm² s sr GV),
      - R is the rigidity (GV),
      - amplitude A is the flux at 1 GV, in the units of J,
      - spectralIndex γ is the steepness of the spectrum (dimensionless)."""
    amplitude: float
    spectralIndex: float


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


def hourlySpectra(protonTable):
    """Finds solar particle events in the hourly GOES fluxes and returns a dictionary from each event hour (Timestamp) to its spectrum.

    The background of a channel is its median over the table, and its scatter 1.4826 times the median absolute deviation (the
    standard deviation for normal noise). An hour belongs to an event when the 334 MeV channel exceeds its background by
    detectionThreshold standard deviations. Fluxes above 500 MeV below the same threshold are taken as zero."""
    background = protonTable.median()
    scatter = 1.4826 * (protonTable - background).abs().median()
    excess = protonTable - background
    spectra = {}
    for hour, hourExcess in excess[excess["flux334"] > detectionThreshold * scatter["flux334"]].iterrows():
        integralIsSignificant = hourExcess["integral500"] > detectionThreshold * scatter["integral500"]
        spectra[hour] = fitSpectrum(hourExcess["flux201"], hourExcess["flux334"], hourExcess["integral500"] if integralIsSignificant else 0.0)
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
    integralFlux = spectrum.amplitude / (spectrum.spectralIndex - 1.0) * binRigidities ** (1.0 - spectrum.spectralIndex)
    binFlux = integralFlux[:-1] - integralFlux[1:]
    altitudeKilometres = np.clip(altitude * kilometresPerFoot, responseAltitudes[0], responseAltitudes[-1])
    upperRow = int(np.clip(np.searchsorted(responseAltitudes, altitudeKilometres), 1, len(responseAltitudes) - 1))
    weight = (altitudeKilometres - responseAltitudes[upperRow - 1]) / (responseAltitudes[upperRow] - responseAltitudes[upperRow - 1])
    response = (1 - weight) * protonDoseResponse()[upperRow - 1] + weight * protonDoseResponse()[upperRow]
    return float(np.pi * np.sum(binFlux * response))
