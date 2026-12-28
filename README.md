# AircrewDose
### Cosmic radiation dose of a flight from recorded and live space weather

**[Open the calculator](https://lfarinaa.github.io/AircrewDose/)** in a browser, without installation.

<p align="center"><img src="docs/figures/doseRateMap.png" alt="World map of the effective dose rate at 37 000 ft with four long-haul routes" width="900"></p>

At cruise altitude the dose rate is about four times higher near the poles than at the equator, and it changes with the activity of the Sun. This calculator follows a flight in steps of two minutes and adds up the dose.

```
 flight path ──► geomagnetic shielding ──► galactic cosmic rays (PARMA 4) ──┐
 (flown or        (cutoff rigidity,                                         ├──► effective dose
  assumed)         IGRF-14, Kp index) ──► solar particles (MAIRE+) ─────────┘
                        ▲                        ▲
            live neutron monitor, Kp index and GOES proton data
```

- Solar activity comes from the Oulu neutron monitor, and solar particle events come from the GOES satellites.
- The path is either the flown one or an assumed one between two airports.
- The web site version computes in the browser and keeps the flight and personal data on the device.
- Every constant in the code names its source.

### Dose by particle
<p align="center"><img src="docs/figures/flightProfile.png" alt="Dose rate by particle and altitude along a flight from Madrid to New York" width="900"></p>

Neutrons and protons give about two thirds of the dose.

### Effect of solar storms
<p align="center"><img src="docs/figures/storms.png" alt="Dose of a London to New York flight by take-off time through the storms of November 2025 and January 2026" width="900"></p>

In November 2025 energetic solar protons added up to 14.5 µSv to this flight. The storm of January 2026 lowered the dose, because it kept galactic cosmic rays away and its protons did not reach flight altitude.

### Dose since 1996
<p align="center"><img src="docs/figures/solarCycle.png" alt="Dose of a London to New York flight for every day since 1996" width="900"></p>

The dose is about a quarter lower at solar maximum than at solar minimum. The strongest storms lower it by a further 40 % for some days.

### Eastbound and westbound flights
<p align="center"><img src="docs/figures/eastWest.png" alt="Doses of four city pairs flown eastbound and westbound, the daily cycle of cosmic rays, and its effect on the dose" width="900"></p>

Westbound flights take longer, and on three of the four routes they give more dose. The hour of departure changes the dose by less than 1 %.

### Comparison with measurements
<p align="center"><img src="docs/figures/measurements.png" alt="Calculated over measured dose of 49 flights, and measured and calculated dose rates against the cutoff rigidity" width="900"></p>

On 49 flights with a radiation meter on board, the calculated doses are on average 6 % below the measured ones, with a scatter of 11 %. CARI-7A, the code of the United States Federal Aviation Administration, agrees equally well within the uncertainties.

### Effect of the body
<p align="center"><img src="docs/figures/bodySize.png" alt="Change of the dose with body size, and with 5 kg more fat or muscle for each particle and neutron energy" width="900"></p>

<p align="center"><img src="docs/figures/bodies.png" alt="Four of the simulated bodies in three dimensions with their bones and organs, and a slice of each at the height of the kidneys" width="800"></p>

The human bodies are simulated with Geant4. Extra tissue lowers the dose from neutrons below 20 MeV and raises it from neutrons above 200 MeV. The effects nearly cancel, so 5 kg more fat lowers the dose by about 0.6 %. Added fat lies under the skin and added muscle below the fat, and the body is simulated without the cabin or a seat. The [manual](docs/MANUAL.md#simplifications-of-the-simulations) lists all simplifications.

```
tools/fetchData.sh
pip install -e .
aircrewdose serve                                        # web page on this computer
aircrewdose flight MAD JFK --time 2026-12-26T10:00       # terminal
python website/buildSite.py                              # web site that computes in the browser, docs/MANUAL.md
```

The models are tested against the sample outputs of the codes they come from. On the 23 reference flights of the European Radiation Dosimetry Group (EURADOS), the ambient dose is on average 6 % above the median of 11 codes at solar minimum and 7 % at solar maximum. An automatic test repeats this comparison. AircrewDose is a research tool and has no approval as a dose assessment service.

The [manual](docs/MANUAL.md) covers usage and the physics, the [parameters](PARAMETERS.md) list every input with its source, and the [notebook](notebooks/flightDose.ipynb) reproduces the figures. The third-party models are free for non-commercial use only.

<sub>Comments, measured flight doses and contributions are welcome.</sub>
