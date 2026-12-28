"""Predictions of standard aircrew dose codes for the same flight, computed on this computer.

  - CARI-7A, the code of the United States Federal Aviation Administration, through OpenCARI (key opencari2026), an independent
    implementation that agrees with the original program within 0.01 % at single points. It needs the data package of the FAA
    (tools/fetchData.sh --with-cari).
  - The median of the codes compared by the European Radiation Dosimetry Group (EURADOS Report 2012-03, key bottollier2012), for the
    airport pairs of that report.
Other codes, such as AVIDOS, EPCARD.Net and SIEVERT, only run as services of their operators, which would mean sending them the flight."""
import sys
from functools import lru_cache
from threading import Lock

import numpy as np
import pandas as pd

from .flightPath import greatCircleDistance
from .paths import repositoryFolder, thirdPartyFolder

cariDataFolder = thirdPartyFolder / "cari7a" / "CARI_7A_DVD"
cariStep = 2  # every second point of the path (4 minutes)
airportMatchDistance = 50.0  # Placeholder: km, how close the ends of a path must be to the airports of a published flight
engineLock = Lock()


@lru_cache(maxsize=1)
def cariEngine():
    """The CARI-7A engine, or None when its data package is not installed. Loading takes some seconds."""
    if not cariDataFolder.exists():
        return None
    sys.path.insert(0, str(thirdPartyFolder / "opencari"))
    import opencari
    return opencari.Engine(str(cariDataFolder))


def cariDose(path):
    """CARI-7A doses of a path (list of dictionaries with name, effectiveDose and ambientDose in µSv, and a note), empty without the
    package. Galactic cosmic rays only, outside the aircraft; the effective dose follows ICRP Publication 103, and in the second entry
    ICRP Publication 60."""
    with engineLock:
        engine = cariEngine()
        if engine is None:
            return []
        sampleTimes = path.sampleTimes
        points = np.unique(np.append(np.arange(0, len(sampleTimes), cariStep), len(sampleTimes) - 1))
        warnings, doses = set(), {}
        for quantity in ("E103", "E60", "H10"):
            rates = []
            for point in points:
                time = sampleTimes[point]
                result = engine.dose_rate(float(path.latitude[point]), float(path.longitude[point]), alt_ft=float(max(path.altitude[point], 0.0)), year=time.year,
                                          month=time.month, day=time.day, hour=time.hour + 1, quantity=quantity, particle=0)  # hour 1 is 00 to 01 UTC
                rates.append(result.value)
                warnings.update(result.warnings)
            doses[quantity] = float(np.trapezoid(rates, np.asarray(path.elapsedTime)[points] / 60.0))
    note = "It covers the galactic part."
    held = [warning for warning in warnings if warning.startswith("solar modulation held")]
    if held:
        note += f" Its solar data end before this flight: {held[0]}."
    if any(warning.startswith("no Kp") or warning.startswith("no Forbush") for warning in warnings):
        note += " It has no storm data for this flight and assumes quiet conditions."
    return [{"name": "CARI-7A (FAA), run with OpenCARI", "effectiveDose": doses["E103"], "ambientDose": doses["H10"], "note": note},
            {"name": "CARI-7A, older effective dose of ICRP 60", "effectiveDose": doses["E60"], "ambientDose": doses["H10"],
             "note": "ICRP 60 gives protons a higher weight. Some services may still report this definition."}]


def euradosMedian(path):
    """Median dose of the codes in EURADOS Report 2012-03 for the same airport pair and direction, at solar minimum and maximum (a list
    of two dictionaries like cariDose), or an empty list."""
    flights = pd.read_csv(repositoryFolder / "data" / "euradosFlights.csv")
    medians = pd.read_csv(repositoryFolder / "data" / "euradosMedians.csv", index_col="flight")
    for number, points in flights.groupby("flight"):
        first, last = points.iloc[0], points.iloc[-1]
        startDistance = greatCircleDistance(path.latitude[0], path.longitude[0], first["latitude"], first["longitude"])
        endDistance = greatCircleDistance(path.latitude[-1], path.longitude[-1], last["latitude"], last["longitude"])
        if max(startDistance, endDistance) < airportMatchDistance:
            note = f"Published flight {first['departure']}-{first['arrival']} with its own route, {last['elapsedTime'] / 60:.1f} h long. It is independent of your date. Its effective dose follows the older ICRP 60, so only the ambient dose compares directly."
            return [{"name": f"Median of the codes in EURADOS 2012, {label}", "effectiveDose": float(medians.loc[number, f"effectiveDose{key}"]),
                     "ambientDose": float(medians.loc[number, f"ambientDose{key}"]), "note": note}
                    for label, key in (("solar minimum", "SolarMinimum"), ("solar maximum", "SolarMaximum"))]
    return []


def otherCodeDoses(path):
    """Predictions of all available codes for a path (list of dictionaries with name, effectiveDose, ambientDose and note)."""
    return cariDose(path) + euradosMedian(path)
