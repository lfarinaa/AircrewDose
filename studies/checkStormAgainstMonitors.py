"""Checks the solar particle model against the neutron monitors in the ground-level enhancement of 11 November 2025.

The spectrum of every hour comes from the GOES-19 protons and the Oulu monitor. It then predicts the increase of the other monitors near sea
level, integrated over the event (% h), which is compared with the measured one (Mishev et al. 2026, table 1, key mishev2026). Oulu is
the only station that enters the spectrum."""
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from aircrewdose.neutronMonitor import galacticCountRate, modulationFromCounts, solarIncrease  # noqa: E402
from aircrewdose.solarParticleDose import eventHours, hourlySpectra, solarDoseRate  # noqa: E402
from aircrewdose.spaceWeather import archivedProtons, ouluCounts, ouluSurveyCountRate  # noqa: E402

# station: (cutoff rigidity in GV, measured increase in % h), stations below 500 m
stations = {"TERA": (0.0, 181), "THUL": (0.0, 138), "MRNY": (0.0, 159), "INVK": (0.1, 160), "FTSM": (0.3, 193), "APTY": (0.5, 165), "PWNK": (0.6, 275),
            "OULU": (0.6, 162), "KERG": (1.1, 181), "YKTS": (1.3, 158), "KIEL2": (2.2, 79), "MOSC": (2.2, 92), "NVBK": (2.6, 104), "NWRK": (2.7, 120),
            "IRKT": (3.0, 53), "DRBS": (3.3, 30), "ROME": (6.1, 2.2), "ATHN": (8.2, 2.4)}

if __name__ == "__main__":
    events = eventHours(archivedProtons(datetime(2025, 11, 1), datetime(2025, 11, 14)).dropna())
    counts = ouluCounts(datetime(2025, 11, 10, tzinfo=timezone.utc), datetime(2025, 11, 14, 23, tzinfo=timezone.utc))
    spectra = hourlySpectra(events, counts, ouluSurveyCountRate())
    modulation = modulationFromCounts(counts["2025-11-10 10":"2025-11-11 09"].mean() / ouluSurveyCountRate())
    print(f"modulation potential {modulation:.0f} MV; pole-to-equator ratio of the galactic count rate {galacticCountRate(400.0) / galacticCountRate(400.0, 15.0):.2f}")
    print(f"{'station':8s}{'cutoff':>7s}{'measured':>10s}{'model':>8s}{'model/measured':>16s}")
    for name, (cutoff, measured) in stations.items():
        model = 100 * sum(solarIncrease(spectrum, modulation, cutoff) for spectrum in spectra.values())
        print(f"{name:8s}{cutoff:7.1f}{measured:10.1f}{model:8.1f}{model / measured:16.2f}")
    polarRates = {hour: solarDoseRate(spectrum, 0.0, 35000.0) for hour, spectrum in spectra.items()}
    for hour in list(polarRates)[:8]:
        print(f"{hour:%d %H:%M}  polar dose rate at 35 000 ft {polarRates[hour]:6.2f} µSv/h, indices {spectra[hour].spectralIndex:.2f} and {spectra[hour].highIndex or np.nan:.2f}")
