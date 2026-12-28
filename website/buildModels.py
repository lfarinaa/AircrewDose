"""Turns the dose models into tables that a web browser can read, for the web site version of the calculator.

Writes to website/site/data:
  - models.json: the axes of the tables, the constants of the calculation and the position of every table in models.bin,
  - models.bin: the tables as 32-bit floating point numbers,
  - cutoffs.bin: the cutoff rigidity grids (MV, unsigned 16-bit integers),
  - airports.json: the airports that have an ICAO or IATA code.
The dose rates are stored as natural logarithms on a grid of solar activity, cutoff rigidity and altitude."""
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from aircrewdose import flightPath, pilot, solarParticleDose, spaceWeather  # noqa: E402
from aircrewdose.airports import airportTable  # noqa: E402
from aircrewdose.calculator import modelUncertainty  # noqa: E402
from aircrewdose.galacticDose import cockpitGeometry, defaultAircraftMass, freeAirGeometry, galacticDoseRates, speciesNames  # noqa: E402
from aircrewdose.geomagnetism import gridEpochs, readEpochGrid, readParmaGrid  # noqa: E402
from aircrewdose.report import weightChange  # noqa: E402
from aircrewdose.standardCodes import airportMatchDistance, cariEngine  # noqa: E402
from aircrewdose.paths import repositoryFolder  # noqa: E402

dataFolder = Path(__file__).resolve().parent / "site" / "data"
wIndexAxis = np.array([-20, 0, 20, 40, 65, 95, 130, 170, 220, 300], dtype=float)  # MV
cutoffAxis = np.array([0, .3, .6, .9, 1.2, 1.5, 1.9, 2.3, 2.8, 3.4, 4, 4.8, 5.6, 6.6, 7.8, 9, 10.5, 12, 14, 16, 18.5])  # GV
altitudeAxis = np.concatenate([np.arange(0, 60000, 3000), [60000]]).astype(float)  # feet
massAxis = np.array([1, 25, 50, 100, 150, 200, 245, 300, 400, 500, 600, 800, 999], dtype=float)  # tonnes
columns = [*speciesNames, "ambientDose"]
cariQuantities = ("E103", "E60", "H10")
hourlyVariation = 0.05  # Placeholder: variation of the CARI-7A factor within a day above which the hourly values are kept
massReference = (80.0, 2.0, 37000.0)  # condition (MV, GV, feet) at which the effect of the aircraft is taken; it varies by under 1 %


def parmaTable():
    """Logarithm of the free-air dose rates of PARMA (µSv/h), [column][W-index][cutoff][altitude]."""
    def ratesAt(wIndex):
        """Dose rates (µSv/h) at one W index (MV), [cutoff and altitude flattened][column]."""
        cutoffs, altitudes = (axis.ravel() for axis in np.meshgrid(cutoffAxis, altitudeAxis, indexing="ij"))
        return galacticDoseRates(wIndex, cutoffs, altitudes, freeAirGeometry)[columns].to_numpy()
    with ThreadPoolExecutor(3) as executor:
        rates = np.stack(list(executor.map(ratesAt, wIndexAxis)))
    return np.log(np.maximum(rates, 1e-9)).reshape(len(wIndexAxis), len(cutoffAxis), len(altitudeAxis), len(columns)).transpose(3, 0, 1, 2)


def massTable():
    """Effect of the aircraft at every mass: factor on the neutron dose, and loss of ambient dose per lost neutron dose."""
    free = galacticDoseRates(*massReference, freeAirGeometry).iloc[0]
    rows = [galacticDoseRates(*massReference, cockpitGeometry(mass)).iloc[0] for mass in massAxis]
    return np.array([[row["neutrons"] / free["neutrons"] for row in rows],
                     [(free["ambientDose"] - row["ambientDose"]) / (free["neutrons"] - row["neutrons"]) for row in rows]])


def cariTable(engine):
    """Heliocentric potentials (MV) and the logarithm of the CARI-7A dose rates (µSv/h) at them, [quantity][potential][cutoff][altitude]."""
    from opencari.engine import Overrides
    months = {engine.spec.potential(year, month)[0]: (year, month) for year in range(1951, 2026) for month in range(1, 13)}
    ordered = np.array(sorted(months))
    potentials = np.unique(ordered[[int(np.argmin(np.abs(ordered - wanted))) for wanted in np.linspace(ordered[0], ordered[-1], 14)]])
    rates = [[[[engine.dose_rate(45.0, 0.0, alt_ft=altitude, year=months[potential][0], month=months[potential][1], quantity=quantity, particle=0,
                                 overrides=Overrides(rv=cutoff, kp=0, forbush=1.0)).value for altitude in altitudeAxis] for cutoff in cutoffAxis]
              for potential in potentials] for quantity in cariQuantities]
    return potentials, np.log(np.maximum(rates, 1e-9))


def forbushFactors(engine, days):
    """Daily factor of CARI-7A for the decreases of cosmic rays after solar storms, in thousandths; None without data."""
    factors = [engine.forbush.lookup(day.year, day.month, day.day, None) for day in days]
    return [None if hours == 0 else round(1000 * factor) for factor, _, hours in factors]


def hourlyForbushFactors(engine, days):
    """The hourly factors, in thousandths, of the days on which they vary by more than hourlyVariation: a dictionary from the day to 24 values."""
    result = {}
    for day in days:
        factors = [engine.forbush.lookup_hour(day.year, day.month, day.day, hour)[0] for hour in range(24)]
        if max(factors) - min(factors) > hourlyVariation:
            result[f"{day:%Y-%m-%d}"] = [round(1000 * factor) for factor in factors]
    return result


def airportRows():
    """Airports with an ICAO or IATA code: [ICAO code, IATA code, name, latitude, longitude, elevation in feet]."""
    table = airportTable()
    table = table[(table["icao_code"] != "") | (table["iata_code"] != "")]
    return [[row.icao_code or row.ident, row.iata_code, row.name_, round(float(row.latitude_deg), 4), round(float(row.longitude_deg), 4), float(row.elevation_ft or 0)]
            for row in table.rename(columns={"name": "name_"}).itertuples()]


def publishedFlights():
    """The EURADOS flights: departure, arrival, end positions, duration (hours) and median doses (µSv)."""
    flights = pd.read_csv(repositoryFolder / "data" / "euradosFlights.csv")
    medians = pd.read_csv(repositoryFolder / "data" / "euradosMedians.csv", index_col="flight")
    return [{"departure": points.iloc[0]["departure"], "arrival": points.iloc[0]["arrival"], "start": points.iloc[0][["latitude", "longitude"]].tolist(),
             "end": points.iloc[-1][["latitude", "longitude"]].tolist(), "duration": points.iloc[-1]["elapsedTime"] / 60, **medians.loc[number].to_dict()}
            for number, points in flights.groupby("flight")]


def main():
    """Writes all the model files."""
    dataFolder.mkdir(parents=True, exist_ok=True)
    tables = {"parma": parmaTable(), "mass": massTable(), "solarResponse": solarParticleDose.protonDoseResponse()}
    engine = cariEngine()
    axes = {"wIndex": wIndexAxis, "cutoff": cutoffAxis, "altitude": altitudeAxis, "mass": massAxis, "solarAltitude": solarParticleDose.responseAltitudes}
    if engine:
        axes["cariPotential"], tables["cari"] = cariTable(engine)
    monitorCurve = spaceWeather.monitorResponseCurve()
    offset, layout = 0, {}
    with open(dataFolder / "models.bin", "wb") as binary:
        for name, table in tables.items():
            layout[name] = {"offset": offset, "shape": list(table.shape)}
            binary.write(np.asarray(table, dtype="<f4").tobytes())
            offset += table.size
    epochs = sorted(gridEpochs)
    activity = spaceWeather.dailyWIndexTable()
    days = pd.date_range(activity.index[0], activity.index[-1], freq="D")
    recorded = activity.reindex(days)
    cari = None
    if engine:
        lastYear, lastMonth = engine.spec.latest()
        months = pd.date_range("1951-01-01", f"{lastYear}-{lastMonth:02d}-01", freq="MS")
        cari = {"start": "1951-01", "potentials": [round(float(engine.spec.potential(month.year, month.month)[0]), 1) for month in months],
                "forbush": forbushFactors(engine, days), "forbushHourly": hourlyForbushFactors(engine, days)}
    grids = np.stack([readParmaGrid()] + [readEpochGrid(epoch) for epoch in epochs])
    (dataFolder / "cutoffs.bin").write_bytes(np.round(grids * 1000).astype("<u2").tobytes())
    constants = {"columns": columns, "axes": {name: np.asarray(axis).tolist() for name, axis in axes.items()}, "layout": layout, "cutoffEpochs": epochs, "cari": cari,
                 "wStart": f"{days[0]:%Y-%m-%d}", "wDailyEnd": f"{days[-1]:%Y-%m-%d}", "wDaily": [None if np.isnan(value) else round(10 * value) for value in recorded],
                 "monitorCurve": {"wIndex": monitorCurve[0].tolist(), "counts": (monitorCurve[1] * spaceWeather.ouluNormalisation).tolist()},
                 "defaultMass": defaultAircraftMass, "modelUncertainty": modelUncertainty, "weightChange": weightChange,
                 "cycleWIndices": {"solarMinimum": spaceWeather.meanWIndex(spaceWeather.solarMinimumYears), "average": spaceWeather.meanWIndex(spaceWeather.solarCycleYears),
                                   "solarMaximum": spaceWeather.meanWIndex(spaceWeather.solarMaximumYears)},
                 "sexFactors": pilot.sexFactors, "referenceSizes": pilot.referenceSizes, "simulatedSizeRange": pilot.simulatedSizeRange,
                 "possibleHeights": pilot.possibleHeights, "possibleWeights": pilot.possibleWeights, "sizeExponents": pilot.sizeExponents(), "bodyParticleEffects": pilot.bodyParticleEffects(),
                 "climbTime": flightPath.typicalClimbTime, "descentTime": flightPath.typicalDescentTime, "groundSpeed": flightPath.typicalGroundSpeed,
                 "cruiseProgress": flightPath.typicalCruiseProgress.tolist(), "cruiseLevels": flightPath.typicalCruiseLevel.tolist(), "earthRadius": flightPath.earthRadius,
                 "protonMass": solarParticleDose.protonMass, "airportMatchDistance": airportMatchDistance, "publishedFlights": publishedFlights()}
    (dataFolder / "models.json").write_text(json.dumps(constants))
    (dataFolder / "airports.json").write_text(json.dumps(airportRows(), ensure_ascii=False, separators=(",", ":")))
    for file in sorted(dataFolder.glob("*.*")):
        print(f"{file.name}: {file.stat().st_size / 1e6:.2f} MB")


if __name__ == "__main__":
    main()
