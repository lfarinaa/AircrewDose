"""The dose of a flight: path, space weather and dose models put together."""
from dataclasses import dataclass, field
from datetime import datetime, timedelta, timezone

import numpy as np
import pandas as pd

from .galacticDose import cockpitGeometry, defaultAircraftMass, freeAirGeometry, galacticDoseRates, speciesNames
from .geomagnetism import quietCutoffRigidity, stormCutoffRigidity
from .pilot import Pilot
from .solarParticleDose import hourlySpectra, solarDoseRate
from .spaceWeather import SolarActivity, SpaceWeatherError, goesProtons, kpIndices, solarActivity

# Relative standard uncertainty of a route dose: spread of 11 codes around their median, 11 % for the effective dose
# (EURADOS Report 2012-03, section 4, key bottollier2012).
modelUncertainty = 0.11


@dataclass
class FlightDose:
    """Result for one flight. galacticDose and solarDose are effective doses (µSv; solarDose is None when no satellite data cover the
    flight), ambientDose the galactic ambient dose equivalent H*(10) (µSv), and profile a table with one row per time step. The table
    holds the time, position, altitude (feet), cutoff rigidity (GV), Kp and dose rates (µSv/h)."""
    galacticDose: float
    solarDose: float | None
    ambientDose: float
    speciesDoses: dict
    solarActivity: SolarActivity
    profile: pd.DataFrame
    pathDescription: str
    pilot: Pilot
    notes: list = field(default_factory=list)

    @property
    def effectiveDose(self):
        """Effective dose of the flight (µSv): galactic plus solar particles."""
        return self.galacticDose + (self.solarDose or 0.0)

    @property
    def uncertainty(self):
        """Standard uncertainty of the galactic dose (µSv) from the differences between models."""
        return modelUncertainty * self.galacticDose

    @property
    def sexSpecificDose(self):
        """Effective dose times the pilot's sex factor (µSv), or None when the sex is not given."""
        return None if self.pilot.sexFactor is None else self.effectiveDose * self.pilot.sexFactor


def integrateOverFlight(doseRate, elapsedTime):
    """Dose (µSv) from dose rates (µSv/h) at elapsed times (minutes), with the trapezoidal rule."""
    return float(np.trapezoid(doseRate, np.asarray(elapsedTime) / 60.0))


def computeFlightDose(path, pilot=Pilot(), aircraftMass=defaultAircraftMass, wIndex=None, kpIndex=None, useLiveProtons=True):
    """Computes the dose of a flight.

    path is a FlightPath and aircraftMass the mass of the aircraft (tonnes; None for free air, as in code comparisons). wIndex (MV)
    and kpIndex (0 to 9) replace the space weather data, and useLiveProtons switches the solar particle calculation. A source that
    cannot be read leaves a note in the result instead of a silent assumption; without solar activity there is no result."""
    notes = []
    sampleTimes = path.sampleTimes
    middleTime = sampleTimes[len(sampleTimes) // 2]
    activity = solarActivity(middleTime) if wIndex is None else SolarActivity(float(wIndex), "given by the user")
    if kpIndex is not None:
        kpValues = np.full(len(sampleTimes), float(kpIndex))
    else:
        try:
            kpValues = kpIndices(sampleTimes)
        except SpaceWeatherError as problem:
            kpValues = np.full(len(sampleTimes), np.nan)
            notes.append(str(problem))
        if np.isnan(kpValues).any():
            notes.append("The geomagnetic index Kp is unknown for part of the flight; a quiet field is assumed there.")
    decimalYear = middleTime.year + (middleTime.timetuple().tm_yday - 1) / 365.25
    cutoffRigidity = stormCutoffRigidity(quietCutoffRigidity(path.latitude, path.longitude, decimalYear), np.nan_to_num(kpValues, nan=0.0))
    geometry = freeAirGeometry if aircraftMass is None else cockpitGeometry(aircraftMass)
    doseRates = galacticDoseRates(activity.wIndex, cutoffRigidity, path.altitude, geometry)
    solarRates, solarNote = solarParticleRates(path, sampleTimes, cutoffRigidity) if useLiveProtons else (None, None)
    if solarNote:
        notes.append(solarNote)
    profile = pd.DataFrame({"time": sampleTimes, "elapsedTime": path.elapsedTime, "latitude": path.latitude, "longitude": path.longitude,
                            "altitude": path.altitude, "cutoffRigidity": cutoffRigidity, "kpIndex": kpValues,
                            "galacticDoseRate": doseRates["effectiveDose"], "solarDoseRate": np.nan if solarRates is None else solarRates})
    return FlightDose(galacticDose=integrateOverFlight(doseRates["effectiveDose"], path.elapsedTime),
                      solarDose=None if solarRates is None else integrateOverFlight(solarRates, path.elapsedTime),
                      ambientDose=integrateOverFlight(doseRates["ambientDose"], path.elapsedTime),
                      speciesDoses={name: integrateOverFlight(doseRates[name], path.elapsedTime) for name in speciesNames},
                      solarActivity=activity, profile=profile, pathDescription=path.description, pilot=pilot, notes=notes)


def solarParticleRates(path, sampleTimes, cutoffRigidity):
    """Solar particle dose rates (µSv/h) along a path, and a note (or None). The rates are None when the satellite files, which hold the
    last 7 days, do not cover the whole flight."""
    now = datetime.now(timezone.utc)
    if sampleTimes[0] > now:
        return None, "Solar particle events cannot be predicted; the solar particle dose of this future flight is not included."
    if sampleTimes[0] < now - timedelta(days=7):
        return None, "The live satellite files hold 7 days only; the solar particle dose of this older flight was not assessed."
    try:
        protonTable = goesProtons()
    except SpaceWeatherError as problem:
        return None, f"The solar particle dose was not assessed. {problem}"
    spectra = hourlySpectra(protonTable)
    lastHour = protonTable.index[-1]
    rates = np.zeros(len(sampleTimes))
    for step, sampleTime in enumerate(sampleTimes):
        hour = min(pd.Timestamp(sampleTime).floor("1h"), lastHour)
        if hour in spectra:
            rates[step] = solarDoseRate(spectra[hour], cutoffRigidity[step], path.altitude[step])
    note = None
    if pd.Timestamp(sampleTimes[-1]) > lastHour + pd.Timedelta(hours=1):
        note = f"The flight continues after the last satellite measurement ({lastHour:%Y-%m-%d %H:%M} UTC), which is held until landing."
    return rates, note
