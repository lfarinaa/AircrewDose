"""Flight paths: read from waypoints, or assumed from the departure and arrival airports."""
from dataclasses import dataclass, replace
from datetime import datetime, timedelta, timezone

import numpy as np
import pandas as pd

from .airports import findAirport

earthRadius = 6371.0  # km, mean radius (IUGG, https://doi.org/10.1007/s001900050278)

# Typical profile of a long-haul flight. The climb time, descent time and speed are medians of the 23 real flight profiles in
# Appendix 2 of EURADOS Report 2012-03 (key bottollier2012; data/euradosFlights.csv).
typicalClimbTime = 20.0          # minutes from take-off to the top of climb
typicalDescentTime = 25.0        # minutes from the top of descent to landing
typicalGroundSpeed = 850.0       # km/h, great-circle distance divided by the flight duration
typicalCruiseProgress = np.array([0.0, 0.25, 0.5, 0.75, 1.0])     # fraction of the cruise time elapsed
typicalCruiseLevel = np.array([300.0, 330.0, 338.0, 363.0, 370.0])  # Placeholder: flight level (hundreds of feet) at those fractions


@dataclass(frozen=True)
class FlightPath:
    """A flight sampled along its path.

    departureTime is the take-off time (timezone-aware datetime, Coordinated Universal Time), elapsedTime the time since take-off
    (minutes), latitude and longitude the position (degrees, north and east positive), altitude the pressure altitude (feet),
    description a sentence that says where the path comes from, and assumed whether it is a guess from the airports."""
    departureTime: datetime
    elapsedTime: np.ndarray
    latitude: np.ndarray
    longitude: np.ndarray
    altitude: np.ndarray
    description: str
    assumed: bool

    @property
    def duration(self):
        """Flight duration (hours)."""
        return float(self.elapsedTime[-1] - self.elapsedTime[0]) / 60.0

    @property
    def sampleTimes(self):
        """Time of every sample (list of datetimes, Coordinated Universal Time)."""
        return [self.departureTime + timedelta(minutes=float(minutes)) for minutes in self.elapsedTime]


def toUnitVector(latitude, longitude):
    """Unit vector(s) from the Earth's centre to a position given in degrees; the last axis holds x, y and z."""
    latitudeRadians, longitudeRadians = np.radians(latitude), np.radians(longitude)
    return np.stack([np.cos(latitudeRadians) * np.cos(longitudeRadians), np.cos(latitudeRadians) * np.sin(longitudeRadians),
                     np.sin(latitudeRadians)], axis=-1)


def greatCircleDistance(startLatitude, startLongitude, endLatitude, endLongitude):
    """Great-circle distance (km) between two positions (degrees)."""
    startVector, endVector = toUnitVector(startLatitude, startLongitude), toUnitVector(endLatitude, endLongitude)
    return earthRadius * np.arctan2(np.linalg.norm(np.cross(startVector, endVector), axis=-1), np.sum(startVector * endVector, axis=-1))


def interpolateGreatCircle(startLatitude, startLongitude, endLatitude, endLongitude, fraction):
    """Positions (latitudes and longitudes, degrees) at the given fractions of the great circle between two positions.

    The position is the spherical linear interpolation v(f) = [sin((1 - f) d) v0 + sin(f d) v1] / sin(d), where
      - v0 and v1 are the unit vectors of the start and the end,
      - f is the fraction of the distance covered (0 to 1),
      - d is the angle between v0 and v1 (radians)."""
    startVector, endVector = toUnitVector(startLatitude, startLongitude), toUnitVector(endLatitude, endLongitude)
    fraction = np.asarray(fraction, dtype=float)[..., None]
    angle = greatCircleDistance(startLatitude, startLongitude, endLatitude, endLongitude) / earthRadius
    if angle < 1e-9:
        position = np.broadcast_to(startVector, fraction.shape[:-1] + (3,))
    else:
        position = (np.sin((1 - fraction) * angle) * startVector + np.sin(fraction * angle) * endVector) / np.sin(angle)
    return np.degrees(np.arcsin(np.clip(position[..., 2], -1, 1))), np.degrees(np.arctan2(position[..., 1], position[..., 0]))


def sampleWaypoints(path, stepLength=2.0):
    """Resamples a path every stepLength minutes (or slightly less): great circles and linear altitude between its waypoints."""
    sampledTimes, latitudes, longitudes, altitudes = [], [], [], []
    for start in range(len(path.elapsedTime) - 1):
        end = start + 1
        stepCount = max(1, int(np.ceil((path.elapsedTime[end] - path.elapsedTime[start]) / stepLength)))
        fraction = np.arange(stepCount + (end == len(path.elapsedTime) - 1)) / stepCount
        latitude, longitude = interpolateGreatCircle(path.latitude[start], path.longitude[start], path.latitude[end], path.longitude[end], fraction)
        sampledTimes.append(path.elapsedTime[start] + fraction * (path.elapsedTime[end] - path.elapsedTime[start]))
        altitudes.append(path.altitude[start] + fraction * (path.altitude[end] - path.altitude[start]))
        latitudes.append(latitude)
        longitudes.append(longitude)
    return replace(path, elapsedTime=np.concatenate(sampledTimes), latitude=np.concatenate(latitudes),
                   longitude=np.concatenate(longitudes), altitude=np.concatenate(altitudes))


def assumedFlightPath(departureCode, arrivalCode, departureTime, duration=None, cruiseLevel=None):
    """Assumes a path between two airports: the great circle, flown with the typical climb, cruise steps and descent.

    departureCode and arrivalCode are ICAO or IATA airport codes and departureTime is the take-off time (Coordinated Universal
    Time). duration (hours) defaults to the great-circle distance divided by the typical ground speed, which
    already includes climb and descent. cruiseLevel (hundreds of feet) replaces the typical cruise steps by one level.
    On flights too short for a full climb and descent, both are shortened and the peak altitude is lowered in proportion."""
    departure, arrival = findAirport(departureCode), findAirport(arrivalCode)
    distance = float(greatCircleDistance(departure.latitude, departure.longitude, arrival.latitude, arrival.longitude))
    if distance < 1.0:
        raise ValueError("The departure and arrival airports are the same")
    durationMinutes = 60.0 * (duration if duration else distance / typicalGroundSpeed)
    climbScale = min(1.0, durationMinutes / (typicalClimbTime + typicalDescentTime))
    climbTime, descentTime = typicalClimbTime * climbScale, typicalDescentTime * climbScale
    cruiseLevels = np.full(len(typicalCruiseLevel), float(cruiseLevel)) if cruiseLevel else typicalCruiseLevel
    if climbScale < 1.0:
        elapsedTime = np.array([0.0, climbTime, durationMinutes])
        altitude = np.array([departure.elevation, 100.0 * cruiseLevels[0] * climbScale, arrival.elevation])
    else:
        cruiseTimes = climbTime + typicalCruiseProgress * (durationMinutes - climbTime - descentTime)
        elapsedTime = np.concatenate([[0.0], cruiseTimes, [durationMinutes]])
        altitude = np.concatenate([[departure.elevation], 100.0 * cruiseLevels, [arrival.elevation]])
        elapsedTime, firstIndices = np.unique(elapsedTime, return_index=True)
        altitude = altitude[firstIndices]
    latitude, longitude = interpolateGreatCircle(departure.latitude, departure.longitude, arrival.latitude, arrival.longitude,
                                                 elapsedTime / durationMinutes)
    description = (f"Assumed path from {departure.name} to {arrival.name}: great circle of {distance:.0f} km, "
                   f"{durationMinutes / 60:.1f} h, {'flight level ' + format(cruiseLevel, '.0f') if cruiseLevel else 'typical cruise levels'}")
    return sampleWaypoints(FlightPath(asUtc(departureTime), elapsedTime, latitude, longitude, altitude, description, True))


def readFlightPath(csvFile):
    """Reads a flown path from a CSV file with the columns time (ISO 8601, Coordinated Universal Time unless it has an offset),
    latitude, longitude (degrees) and altitude (feet), one row per waypoint."""
    table = pd.read_csv(csvFile)
    missingColumns = {"time", "latitude", "longitude", "altitude"} - set(table.columns)
    if missingColumns:
        raise ValueError(f"The path file lacks the columns {sorted(missingColumns)}")
    if len(table) < 2 or table[["time", "latitude", "longitude", "altitude"]].isna().any().any():
        raise ValueError("The path file needs at least two complete rows")
    times = pd.to_datetime(table["time"], utc=True)
    elapsedTime = (times - times.iloc[0]).dt.total_seconds().to_numpy() / 60.0
    if np.any(np.diff(elapsedTime) <= 0):
        raise ValueError("The times of the path file must increase")
    if (table["latitude"].abs() > 90).any() or (table["longitude"].abs() > 360).any():
        raise ValueError("Latitudes must be within -90 to 90 degrees and longitudes within -180 to 360")
    if table["altitude"].max() < 1000:
        raise ValueError("Altitudes must be in feet; the highest one is below 1000 (are they flight levels?)")
    path = FlightPath(times.iloc[0].to_pydatetime(), elapsedTime, table["latitude"].to_numpy(float), table["longitude"].to_numpy(float),
                      table["altitude"].to_numpy(float), f"Path of {len(table)} waypoints", False)
    return sampleWaypoints(path)


def asUtc(time):
    """Returns the datetime in Coordinated Universal Time; one without a time zone is taken to be in it already."""
    return time.replace(tzinfo=timezone.utc) if time.tzinfo is None else time.astimezone(timezone.utc)
