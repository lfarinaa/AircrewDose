# AircrewDose
### The cosmic radiation dose of a flight, computed with the space weather of the day

<p align="center"><img src="docs/figures/doseRateMap.png" alt="World map of the effective dose rate at 37 000 ft with four long-haul routes" width="900"></p>

At cruise altitude the dose rate changes about fourfold between the equator and the poles, and with the activity of the Sun. This calculator follows a flight through that field in two-minute steps.

```
 flight path ──► geomagnetic shielding ──► galactic cosmic rays (PARMA 4) ──┐
 (flown or        (cutoff rigidity,                                         ├──► effective dose
  assumed)         IGRF-14, Kp index) ──► solar particles (MAIRE+) ─────────┘
                        ▲                        ▲
            live neutron monitor, Kp index and GOES proton data
```

- **Live space weather.** Solar activity comes from the Oulu neutron monitor, and solar particle events from the GOES satellites.
- **Your path or an assumed one.** Give the flown waypoints, or only the two airports.
- **Private.** The web site version computes in the browser, so no flight or personal data leave the device.
- **Open and traceable.** Every constant in the code names its source.

### Which particles give the dose
<p align="center"><img src="docs/figures/flightProfile.png" alt="Dose rate along a flight from Madrid to New York, split by particle, and the altitude" width="900"></p>

Neutrons and protons that cosmic rays knock out of the air give more than half of it.

### Solar storms work both ways
<p align="center"><img src="docs/figures/storms.png" alt="Dose of a London to New York flight by take-off time through the storms of November 2025 and January 2026" width="900"></p>

In November 2025 energetic solar protons added up to 14.5 µSv to one flight. In January 2026 the storm only swept galactic cosmic rays away.

### Thirty years of the same flight
<p align="center"><img src="docs/figures/solarCycle.png" alt="Dose of a London to New York flight for every day since 1996" width="900"></p>

An active Sun lowers the dose by a quarter, and the strongest storms by up to about 40 % for some days.

### East or west, day or night
<p align="center"><img src="docs/figures/eastWest.png" alt="Doses of four city pairs flown eastbound and westbound, the daily cycle of cosmic rays, and its effect on the dose" width="900"></p>

Westbound flights take longer against the wind and mostly give more dose. The hour of departure changes it by less than 1 %.

```
tools/fetchData.sh
pip install -e .
aircrewdose serve                                        # web page on this computer
aircrewdose flight MAD JFK --time 2026-12-26T10:00       # terminal
python website/buildSite.py                              # web site that computes in the browser, docs/MANUAL.md
```

**Status.** The model chain is complete and tested against the sample outputs of the codes it uses. The comparison of route doses with the 23 reference flights of the European Radiation Dosimetry Group (EURADOS) is not done yet. This is a research tool, not an approved dose assessment service.

The [manual](docs/MANUAL.md) covers usage and the physics, the [parameters](PARAMETERS.md) list every input with its source, and the [notebook](notebooks/flightDose.ipynb) reproduces the figures. The third-party models are free for non-commercial use only.

<sub>Comments, measured flight doses and contributions are welcome.</sub>
