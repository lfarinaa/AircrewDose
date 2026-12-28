"""Response of a sea-level neutron monitor to galactic and solar protons, which measures the energetic end of a solar particle spectrum.

The count rate of a standard monitor is N = Σ_i ∫ J_i(R) Y_i(R) dR above the cutoff rigidity, where
  - J_i is the flux of particle species i at the top of the atmosphere, per (m² s sr GV),
  - Y_i is the yield function, the counts per unit flux (m² sr), from table 1 of Mishev et al. 2013 with its correction (key mishev2016),
  - R is the rigidity (GV)."""
from functools import lru_cache

import numpy as np
from scipy.optimize import brentq

protonMass = 0.93827209  # GeV, rest energy of the proton (Particle Data Group, https://pdg.lbl.gov)
nucleonMass = 0.931494   # GeV, atomic mass unit (CODATA), for the nucleons of helium and heavier nuclei
yieldProtonRigidity = np.array([0.7, 1, 2, 3, 4, 5, 10, 20, 50, 100, 500, 1000])  # GV
yieldProton = np.array([7.26e-9, 8.46e-6, 1.21e-3, 5.42e-3, 9.43e-3, 0.02, 0.109, 0.229, 0.59, 0.992, 3.35, 6.67])  # m² sr
yieldHeliumEnergy = np.array([1, 2, 3, 4, 5, 10, 20, 49.1, 99.1, 499.1, 999.1])  # GeV per nucleon
yieldHelium = np.array([1.54e-3, 8.64e-3, 1.72e-2, 2.91e-2, 4.72e-2, 8.37e-2, 0.215, 0.59, 0.992, 3.35, 6.67])  # m² sr per nucleon
heliumNucleonFraction = 0.3  # nucleons of helium and heavier nuclei per proton in the local interstellar flux (Usoskin et al. 2011, https://doi.org/10.1029/2010JA016105)
surveyModulation = 400.0  # MV, modulation potential of the solar minimum of 1996-1997 (Mishev et al. 2013, section 3)
rigidityGrid = np.geomspace(0.7, 1000.0, 2000)  # GV, the range of the yield table


def logInterpolate(x, xValues, yValues):
    """Interpolates linearly in the logarithms of x and y; zero below the first value."""
    return np.where(x < xValues[0], 0.0, np.exp(np.interp(np.log(np.maximum(x, xValues[0])), np.log(xValues), np.log(yValues))))


def galacticFlux(kineticEnergy, modulation, restEnergy, chargePerNucleon):
    """Galactic flux per (m² s sr GeV per nucleon), force-field approximation: J(T) = J_LIS(T + Φ) T (T + 2 m) / ((T + Φ)(T + Φ + 2 m)), where
      - T is the kinetic energy per nucleon (GeV) and m the rest energy per nucleon (GeV),
      - Φ is the modulation potential (converted from MV) times the charge per nucleon (GeV),
      - J_LIS = 1.9e4 P^-2.78 / (1 + 0.4866 P^-2.51) is the interstellar proton flux (Usoskin et al. 2005,
        https://doi.org/10.1029/2005JA011250), with P = sqrt(E (E + 2 m)) in GV at the energy E."""
    shifted = kineticEnergy + modulation / 1000.0 * chargePerNucleon
    momentum = np.sqrt(shifted * (shifted + 2 * restEnergy))
    interstellar = 1.9e4 * momentum**-2.78 / (1 + 0.4866 * momentum**-2.51)
    return interstellar * kineticEnergy * (kineticEnergy + 2 * restEnergy) / (shifted * (shifted + 2 * restEnergy))


@lru_cache(maxsize=512)
def galacticCountRate(modulation, cutoffRigidity=0.0):
    """Count rate of the monitor from galactic cosmic rays (arbitrary but fixed normalisation) above a cutoff rigidity (GV)."""
    grid = rigidityGrid[rigidityGrid >= cutoffRigidity]
    protonEnergy = np.sqrt(grid**2 + protonMass**2) - protonMass
    protons = galacticFlux(protonEnergy, modulation, protonMass, 1.0) * grid / (protonEnergy + protonMass) * logInterpolate(grid, yieldProtonRigidity, yieldProton)
    heliumEnergy = np.sqrt((grid / 2) ** 2 + nucleonMass**2) - nucleonMass  # two nucleons per unit charge
    heliumFlux = heliumNucleonFraction * galacticFlux(heliumEnergy, modulation, nucleonMass, 0.5) * grid / 4 / (heliumEnergy + nucleonMass)
    return float(np.trapezoid(protons + heliumFlux * logInterpolate(heliumEnergy, yieldHeliumEnergy, yieldHelium), grid))


def modulationFromCounts(countRatio):
    """Modulation potential (MV) at which the model gives a polar count rate countRatio times that of the 1996-1997 solar minimum."""
    return brentq(lambda modulation: galacticCountRate(modulation) / galacticCountRate(surveyModulation) - countRatio, 0.0, 5000.0)


def solarIncrease(spectrum, modulation, cutoffRigidity=0.0):
    """Relative increase of the count rate caused by solar protons with the given spectrum (solarParticleDose.SolarProtonSpectrum)."""
    grid = rigidityGrid[rigidityGrid >= cutoffRigidity]
    solarRate = np.trapezoid(1e4 * spectrum.flux(grid) * logInterpolate(grid, yieldProtonRigidity, yieldProton), grid)  # 1e4 cm² per m²
    return float(solarRate / galacticCountRate(modulation, cutoffRigidity))
