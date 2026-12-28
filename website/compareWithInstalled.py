"""Compares the web site version with the installed calculator on real flights with the recorded space weather; needs the network and the built site. Prints both doses."""
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np
from py_mini_racer import MiniRacer

websiteFolder = Path(__file__).resolve().parent
sys.path.insert(0, str(websiteFolder.parent / "src"))
from aircrewdose import assumedFlightPath, computeFlightDose  # noqa: E402

dataFolder = websiteFolder / "site" / "data"
yesterday = datetime.now(timezone.utc) - timedelta(days=1)
flights = [("LHR", "JFK", "2025-11-11T09:00"), ("LHR", "JFK", "2025-11-11T14:00"), ("JFK", "HKG", "2025-11-11T09:00"), ("MAD", "JFK", "2025-11-12T06:00"), ("LHR", "JFK", "2026-01-19T21:00"),
           ("LHR", "JFK", "2024-05-11T00:00"), ("MAD", "BOG", "2015-03-17T15:00"), ("CDG", "JFK", "2026-11-25T13:00"), ("SYD", "SCL", f"{yesterday:%Y-%m-%dT%H:00}"), ("CDG", "JFK", "2027-03-01T10:00")]


def main():
    """Runs the comparison."""
    engine = MiniRacer()
    engine.eval((websiteFolder / "flightDose.js").read_text())
    contents = [(dataFolder / f"{name}.json").read_text() for name in ("models", "weather", "airports")]
    tables, cutoffs = np.fromfile(dataFolder / "models.bin", dtype="<f4").astype(float).tolist(), np.fromfile(dataFolder / "cutoffs.bin", dtype="<u2").tolist()
    engine.eval(f"const calculator = createCalculator({', '.join(contents)}, new Float32Array({tables}), new Uint16Array({cutoffs}));")
    with ThreadPoolExecutor(3) as executor:
        installed = list(executor.map(lambda flight: computeFlightDose(assumedFlightPath(flight[0], flight[1], datetime.fromisoformat(flight[2]))), flights))
    show = lambda value: "  none" if value is None else f"{value:6.2f}"
    print("flight                    galactic (installed, site)  solar          CARI-7A        highest Kp  W")
    for (departure, arrival, time), dose in zip(flights, installed):
        site = json.loads(engine.eval(f"JSON.stringify(calculator({json.dumps(dict(departure=departure, arrival=arrival, time=time))}))"))
        kp = dose.profile["kpIndex"]
        print(departure, arrival, time, show(dose.galacticDose), show(site["galacticDose"]), "|", show(dose.solarDose), show(site["solarDose"]), "|", show(dose.standardCodes[1]["effectiveDose"]), show(site["standardCodes"][1]["effectiveDose"]),
              "|", show(None if kp.isna().all() else kp.max()), show(site["highestKp"]), "|", show(dose.solarActivity.wIndex), show(site["solarActivityIndex"]))


if __name__ == "__main__":
    main()
