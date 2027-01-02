"""The dose of a flight: path, space weather and dose models put together."""
from dataclasses import dataclass, field
from datetime import datetime, timedelta, timezone

import numpy as np
import pandas as pd

from .galacticDose import cockpitGeometry, defaultAircraftMass, freeAirGeometry, galacticDoseRates, speciesNames
from .geomagnetism import quietCutoffRigidity, stormCutoffRigidity
from .pilot import Pilot
from .standardCodes import otherCodeDoses
from .solarParticleDose import eventHours, hourlySpectra, solarDoseRate
from .spaceWeather import (SolarActivity, SpaceWeatherError, archivedProtons, forecastKpIndices, goesArchiveStart, goesProtons, kpIndices, meanWIndex,
                           ouluCounts, ouluSurveyCountRate, solarActivity, solarCycleYears, solarMaximumYears, solarMinimumYears, stormForecast)

# Relative standard uncertainty of a route dose: spread of 11 codes around their median, 11 % for the effective dose
# (EURADOS Report 2012-03, section 4, key bottollier2012).
modelUncertainty = 0.11


@dataclass
class FlightDose:
    """Result for one flight. galacticDose and solarDose are effective doses (µSv; solarDose is None when no satellite data cover the
    flight), ambientDose the galactic ambient dose equivalent H*(10) (µSv), and profile a table with one row per time step. The table
    holds the time, position, altitude (feet), cutoff rigidity (GV), Kp and dose rates (µSv/h). solarCycleDoses holds the galactic dose (µSv) of the same path at
    the mean activity of solar minima, of two whole cycles and of solar maxima, in a quiet geomagnetic field, and standardCodes the predictions of other codes (standardCodes.py). The columns
    neutronsDoseRate and so on of the profile split the galactic dose rate by particle. kpIsForecast says whether a Kp comes from the forecast of NOAA, and stormChances holds
    its chance (%) of a solar radiation storm on each day of a future flight (None without one). warning says what was estimated because its data have not arrived yet, or is None."""
    galacticDose: float
    solarDose: float | None
    ambientDose: float
    speciesDoses: dict
    solarActivity: SolarActivity
    profile: pd.DataFrame
    pathDescription: str
    pilot: Pilot
    solarCycleDoses: dict | None
    standardCodes: list | None
    notes: list = field(default_factory=list)
    warning: str | None = None
    kpIsForecast: bool = False
    stormChances: dict | None = None

    @property
    def effectiveDose(self):
        """Effective dose of the flight (µSv): galactic plus solar particles."""
        return self.galacticDose + (self.solarDose or 0.0)

    @property
    def uncertainty(self):
        """Standard uncertainty of the galactic dose (µSv) from the differences between models."""
        return modelUncertainty * self.galacticDose

    @property
    def personalDose(self):
        """Estimate for the pilot's sex and, when given, height and weight (µSv): effective dose times the sex and size factors. None when
        the sex is not given."""
        if self.pilot.sexFactor is None:
            return None
        return self.effectiveDose * self.pilot.sexFactor * (self.pilot.sizeFactor[0] if self.pilot.sizeFactor else 1.0)


def integrateOverFlight(doseRate, elapsedTime):
    """Dose (µSv) from dose rates (µSv/h) at elapsed times (minutes), with the trapezoidal rule."""
    return float(np.trapezoid(doseRate, np.asarray(elapsedTime) / 60.0))


def computeFlightDose(path, pilot=Pilot(), aircraftMass=defaultAircraftMass, wIndex=None, kpIndex=None, useLiveProtons=True, withComparisons=True):
    """Computes the dose of a flight.

    path is a FlightPath and aircraftMass the mass of the aircraft (tonnes; None for free air, as in code comparisons). wIndex (MV)
    and kpIndex (0 to 9) replace the space weather data, and useLiveProtons switches the solar particle calculation.
    withComparisons=False leaves out the doses over the solar cycle and of the standard codes, to save time. A source that
    cannot be read, or has no data for a recent flight yet, is replaced by an estimate, and the warning of the result says so."""
    notes, estimates = [], []
    sampleTimes = path.sampleTimes
    middleTime = sampleTimes[len(sampleTimes) // 2]
    now = datetime.now(timezone.utc)
    activity = solarActivity(middleTime) if wIndex is None else SolarActivity(float(wIndex), "given by the user")
    if activity.isMissing:
        estimates.append("solar activity is the mean of the last 27 days")
    isForecast, forecast = np.zeros(len(sampleTimes), dtype=bool), None
    if kpIndex is not None:
        kpValues = np.full(len(sampleTimes), float(kpIndex))
    else:
        try:
            kpValues = kpIndices(sampleTimes)
        except SpaceWeatherError as problem:
            kpValues = np.full(len(sampleTimes), np.nan)
            notes.append(str(problem))
        if np.isnan(kpValues).any():
            forecast = forecastFor(sampleTimes, now)
            if forecast:
                predicted = forecastKpIndices(forecast, sampleTimes)
                isForecast = np.isnan(kpValues) & ~np.isnan(predicted)
                kpValues = np.where(isForecast, predicted, kpValues)
            isUnknown, isPast = np.isnan(kpValues), np.array([time <= now for time in sampleTimes])
            isRecent = np.array([now - timedelta(days=recentDays) < time <= now for time in sampleTimes])
            isSoon = np.array([now < time <= now + timedelta(days=forecastExpected) for time in sampleTimes])
            if (isForecast & isPast).any():
                estimates.append("the magnetic field follows the forecast of NOAA, because its index Kp is missing")
            if (isUnknown & isRecent).any():
                estimates.append("the magnetic field is assumed to be quiet, because its index Kp is missing")
            elif (isUnknown & isSoon).any():
                estimates.append("the magnetic field is assumed to be quiet, because the forecast of NOAA is missing")
            elif isUnknown.any():
                notes.append("The geomagnetic index Kp is unknown for part of the flight, and a quiet field is assumed there.")
    if pilot.isOutsideSimulatedSizes:
        notes.append("The height and weight are outside the range of the simulated bodies, so the size correction is an extrapolation.")
    decimalYear = middleTime.year + (middleTime.timetuple().tm_yday - 1) / 365.25
    quietCutoff = quietCutoffRigidity(path.latitude, path.longitude, decimalYear)
    cutoffRigidity = stormCutoffRigidity(quietCutoff, np.nan_to_num(kpValues, nan=0.0))
    geometry = freeAirGeometry if aircraftMass is None else cockpitGeometry(aircraftMass)
    doseRates = galacticDoseRates(activity.wIndex, cutoffRigidity, path.altitude, geometry)
    stormChances = None
    if useLiveProtons and sampleTimes[0] > now:
        forecast = forecast or forecastFor(sampleTimes, now)
        days = sorted({f"{time:%Y-%m-%d}" for time in sampleTimes})
        stormChances = {day: forecast.stormChances[day] for day in days if day in forecast.stormChances} or None if forecast else None
    solarRates, solarNote, solarEstimate = solarParticleRates(path, sampleTimes, cutoffRigidity) if useLiveProtons else (None, None, None)
    if solarEstimate:
        estimates.append(solarEstimate)
    if solarNote:
        notes.append(solarNote)
    if solarRates is not None and solarRates.max() > 0:
        notes.append("The solar particle dose is known to a factor of about 2. The stated uncertainty covers only the galactic part.")
    profile = pd.DataFrame({"time": sampleTimes, "elapsedTime": path.elapsedTime, "latitude": path.latitude, "longitude": path.longitude,
                            "altitude": path.altitude, "cutoffRigidity": cutoffRigidity, "kpIndex": kpValues,
                            "galacticDoseRate": doseRates["effectiveDose"], **{f"{name}DoseRate": doseRates[name] for name in speciesNames}, "solarDoseRate": np.nan if solarRates is None else solarRates})
    return FlightDose(galacticDose=integrateOverFlight(doseRates["effectiveDose"], path.elapsedTime),
                      solarDose=None if solarRates is None else integrateOverFlight(solarRates, path.elapsedTime),
                      ambientDose=integrateOverFlight(doseRates["ambientDose"], path.elapsedTime),
                      speciesDoses={name: integrateOverFlight(doseRates[name], path.elapsedTime) for name in speciesNames},
                      solarActivity=activity, profile=profile, pathDescription=path.description, pilot=pilot,
                      solarCycleDoses=cycleDoses(path, quietCutoff, geometry) if withComparisons else None,
                      standardCodes=standardCodeDoses(path, activity.wIndex, cutoffRigidity) if withComparisons else None, notes=notes, warning=warningText(estimates),
                      kpIsForecast=bool(isForecast.any()), stormChances=stormChances)


coarseStep = 4  # every fourth point of the path (8 minutes) is enough for the comparison doses, tests/test_models.py


def quietFieldDoses(path, quietCutoff, geometry, wIndices):
    """Galactic doses (µSv) of a path in a quiet geomagnetic field at several values of the W-index (MV); quietCutoff is in GV. Computed at
    every coarseStep-th point of the path, to save time."""
    points = np.unique(np.append(np.arange(0, len(path.elapsedTime), coarseStep), len(path.elapsedTime) - 1))
    count = len(wIndices)
    rates = galacticDoseRates(np.repeat(wIndices, len(points)), np.tile(quietCutoff[points], count), np.tile(path.altitude[points], count), geometry)
    return [integrateOverFlight(rate, path.elapsedTime[points]) for rate in rates["effectiveDose"].to_numpy().reshape(count, len(points))]


def standardCodeDoses(path, wIndex, cutoffRigidity):
    """Predictions of standard codes for a path (list of dictionaries, see standardCodes.py), preceded by the galactic dose of this
    calculator without the shielding of the aircraft, which the other codes do not include. wIndex is in MV and cutoffRigidity in GV."""
    points = np.unique(np.append(np.arange(0, len(path.elapsedTime), coarseStep), len(path.elapsedTime) - 1))
    rates = galacticDoseRates(wIndex, cutoffRigidity[points], path.altitude[points], freeAirGeometry)
    own = {"name": "This calculator (PARMA 4), outside the aircraft", "effectiveDose": integrateOverFlight(rates["effectiveDose"], path.elapsedTime[points]),
           "ambientDose": integrateOverFlight(rates["ambientDose"], path.elapsedTime[points]), "note": "It covers the galactic part, as the codes below do."}
    return [own, *otherCodeDoses(path)]


def cycleDoses(path, quietCutoff, geometry):
    """Galactic doses (µSv) of a path at the mean solar activity of minima, whole cycles and maxima (quietCutoff in GV)."""
    wIndices = [meanWIndex(years) for years in (solarMinimumYears, solarCycleYears, solarMaximumYears)]
    return dict(zip(("solarMinimum", "average", "solarMaximum"), quietFieldDoses(path, quietCutoff, geometry, wIndices)))


backgroundDays = 10  # days before a past flight whose median proton flux is the background; longer than most events


def warningText(estimates):
    """The warning for a flight whose space weather data have not all arrived, or None; estimates lists what replaces them."""
    if not estimates:
        return None
    return f"This result is an estimate, because some space weather data for this flight have not arrived yet: {'; '.join(estimates)}. Please try again tomorrow."


longestHold = 24  # Placeholder: hours that the last proton measurement is used for when later ones are missing
recentDays = 4    # Placeholder: days for which missing data can still arrive; the archive of protons appears with a delay
forecastReach = 4     # days after which NOAA's three-day forecast has certainly ended
forecastExpected = 2  # Placeholder: days ahead for which a forecast must exist even when the record of the web site is a day old
notIncluded = "the dose from solar particles is not included"


def forecastFor(sampleTimes, now):
    """The StormForecast for a flight, or None when it cannot cover the flight (list of datetimes) or cannot be read."""
    if sampleTimes[-1] < now - timedelta(days=recentDays) or sampleTimes[0] > now + timedelta(days=forecastReach):
        return None
    try:
        return stormForecast()
    except SpaceWeatherError:
        return None


def solarParticleRates(path, sampleTimes, cutoffRigidity):
    """Solar particle dose rates (µSv/h) along a path, a note (or None), and the words for the warning when data are missing that can still arrive (or None).

    The protons come from the live GOES files (last 7 days) or from the GOES-19 archive. An hour without data takes the last measurement of the longestHold hours before it, if the data can still arrive.
    The rates are None when the protons cannot be assessed."""
    now = datetime.now(timezone.utc)
    if sampleTimes[0] > now:
        return None, "The dose of a solar particle event cannot be predicted, so the result of this future flight does not include one.", None
    if sampleTimes[0] < goesArchiveStart:
        return None, f"The solar particle dose was not assessed: the proton archive in use starts on {goesArchiveStart:%Y-%m-%d}.", None
    isLive, isRecent = sampleTimes[0] >= now - timedelta(days=7), sampleTimes[-1] >= now - timedelta(days=recentDays)

    def notAssessed(reason):
        """Result without rates: a warning for a recent flight, and the reason as a note."""
        return None, reason, notIncluded if isRecent else None
    try:
        protonTable = goesProtons() if isLive else archivedProtons(sampleTimes[0] - timedelta(days=backgroundDays), sampleTimes[-1])
    except SpaceWeatherError as problem:
        return notAssessed(f"The solar particle dose was not assessed. {problem}")
    protonTable = protonTable.dropna()
    flightHours = pd.DatetimeIndex([min(time, now) for time in sampleTimes]).floor("1h")  # hours after now take the present one
    positions = protonTable.index.searchsorted(flightHours, side="right") - 1
    measuredHours = protonTable.index[np.maximum(positions, 0)]
    isMissing = measuredHours != flightHours
    if isMissing.any() and not isRecent:
        return notAssessed("The solar particle dose was not assessed: the satellite data have a gap during the flight.")
    if (positions < 0).any() or (flightHours - measuredHours > pd.Timedelta(hours=longestHold)).any():
        return None, None, notIncluded
    events = eventHours(protonTable)
    spectra = {}
    if len(events) and measuredHours.isin(events.index).any():
        try:
            monitorCounts = ouluCounts((events.index[0] - pd.Timedelta(hours=25)).to_pydatetime(), min(events.index[-1] + pd.Timedelta(hours=1), pd.Timestamp(now)).to_pydatetime())
            spectra = hourlySpectra(events, monitorCounts, ouluSurveyCountRate())
        except SpaceWeatherError as problem:
            return notAssessed(f"A solar particle event is in progress, but its dose was not assessed. {problem}")
    rates = np.array([solarDoseRate(spectra[hour], cutoffRigidity[step], path.altitude[step]) if hour in spectra else 0.0 for step, hour in enumerate(measuredHours)])
    note = "The flight has not landed yet, so the last satellite measurement is held until landing." if sampleTimes[-1] > now else None
    estimate = f"solar particles are taken from the last measurement ({measuredHours[isMissing][0]:%Y-%m-%d %H:%M} UTC)" if isMissing.any() else None
    return rates, note, estimate
