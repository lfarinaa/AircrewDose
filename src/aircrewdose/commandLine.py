"""Command line: one flight, a logbook of flights, or the local web page."""
import argparse
import json
from datetime import datetime

import pandas as pd

from .calculator import computeFlightDose
from .flightPath import assumedFlightPath, readFlightPath
from .galacticDose import defaultAircraftMass
from .pilot import Pilot
from .report import annualLimit, assessmentLevel, resultDictionary, resultText, strictLevel


def buildParser():
    """The argument parser with the subcommands flight, logbook and serve."""
    parser = argparse.ArgumentParser(prog="aircrewdose", description="Cosmic radiation dose of a flight, with live space weather")
    commands = parser.add_subparsers(dest="command", required=True)
    flight = commands.add_parser("flight", help="dose of one flight")
    flight.add_argument("departure", nargs="?", help="ICAO or IATA code of the departure airport")
    flight.add_argument("arrival", nargs="?", help="ICAO or IATA code of the arrival airport")
    flight.add_argument("--time", type=datetime.fromisoformat, help="take-off time (ISO 8601, Coordinated Universal Time)")
    flight.add_argument("--path", help="CSV file with the flown path: time, latitude, longitude, altitude (feet)")
    flight.add_argument("--duration", type=float, help="flight duration (hours), for an assumed path")
    flight.add_argument("--level", type=float, help="cruise flight level (hundreds of feet), for an assumed path")
    flight.add_argument("--mass", type=float, default=defaultAircraftMass, help="aircraft mass (tonnes)")
    flight.add_argument("--sex", choices=["female", "male"])
    flight.add_argument("--height", type=float, help="height (cm)")
    flight.add_argument("--weight", type=float, help="weight (kg)")
    flight.add_argument("--pregnant", action="store_true")
    flight.add_argument("--json", action="store_true", help="print the result as JSON")
    logbook = commands.add_parser("logbook", help="total dose of the flights in a CSV file")
    logbook.add_argument("file", help="CSV file with the columns departure, arrival, time and, optionally, duration, level and mass")
    logbook.add_argument("--sex", choices=["female", "male"])
    serve = commands.add_parser("serve", help="open the calculator as a web page on this computer")
    serve.add_argument("--port", type=int, default=8350)
    return parser


def logbookDoses(logbookFile, pilot):
    """Doses of all the flights in a logbook file (pandas DataFrame with the columns galacticDose, solarDose and effectiveDose, µSv)."""
    logbook = pd.read_csv(logbookFile)
    optional = lambda row, column: float(row[column]) if column in row and pd.notna(row[column]) else None
    results = []
    for _, row in logbook.iterrows():
        path = assumedFlightPath(row["departure"], row["arrival"], datetime.fromisoformat(row["time"]), optional(row, "duration"), optional(row, "level"))
        dose = computeFlightDose(path, pilot, optional(row, "mass") or defaultAircraftMass)
        results.append({**row, "galacticDose": dose.galacticDose, "solarDose": dose.solarDose, "effectiveDose": dose.effectiveDose})
    return pd.DataFrame(results)


def main():
    """Runs the command line."""
    parser = buildParser()
    arguments = parser.parse_args()
    if arguments.command == "serve":
        from .webPage import serve
        serve(arguments.port)
        return
    try:
        if arguments.command == "logbook":
            doses = logbookDoses(arguments.file, Pilot(arguments.sex))
            print(doses.round(2).to_string(index=False))
            total = doses["effectiveDose"].sum() / 1000.0
            print(f"\nTotal: {total:.2f} mSv in {len(doses)} flights. Levels per year: assessment above {assessmentLevel:.0f} mSv, "
                  f"stricter requirements above {strictLevel:.0f} mSv, limit {annualLimit:.0f} mSv (Directive 2013/59/Euratom).")
            return
        if arguments.path:
            path = readFlightPath(arguments.path)
        elif arguments.departure and arguments.arrival and arguments.time:
            path = assumedFlightPath(arguments.departure, arguments.arrival, arguments.time, arguments.duration, arguments.level)
        else:
            parser.error("give either --path, or both airports and --time")
        dose = computeFlightDose(path, Pilot(arguments.sex, arguments.pregnant, arguments.height, arguments.weight), arguments.mass)
    except (ValueError, RuntimeError) as problem:
        parser.exit(1, f"Error: {problem}\n")
    print(json.dumps(resultDictionary(dose), indent=1) if arguments.json else resultText(dose))


if __name__ == "__main__":
    main()
