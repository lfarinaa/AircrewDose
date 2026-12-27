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

- **Live space weather.** Solar activity comes from the Oulu neutron monitor, averaged over the 24 hours around the flight, and solar particle events from the GOES satellites.
- **Your path or an assumed one.** Give the flown waypoints, or only the two airports.
- **Open and traceable.** Every constant in the code names its source.

<p align="center"><img src="docs/figures/flightProfile.png" alt="Dose rate and altitude along a flight from Madrid to New York, and the dose by particle" width="900"></p>

```
tools/fetchData.sh
pip install -e .
aircrewdose serve                                        # web page on this computer
aircrewdose flight MAD JFK --time 2026-12-26T10:00       # terminal
```

**Status.** The model chain is complete and tested against the sample outputs of the codes it uses. The comparison of route doses with the 23 reference flights of the European Radiation Dosimetry Group (EURADOS) is not done yet. This is a research tool, not an approved dose assessment service.

The [manual](docs/MANUAL.md) covers usage and the physics, the [parameters](PARAMETERS.md) list every input with its source, and the [notebook](notebooks/flightDose.ipynb) reproduces the figures. The third-party models are free for non-commercial use only.

<sub>Comments, measured flight doses and contributions are welcome.</sub>
