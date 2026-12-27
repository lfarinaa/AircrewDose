# Parameters

| Input | Value | Where | Source |
|---|---|---|---|
| Effective dose coefficients | PARMA table `ICRP116.inp` | `native/parmaDoseRates.cpp` | ICRP Publication 116, isotropic |
| Aircraft mass (default) | 245 t | `galacticDose.py` | Airbus 340 of PARMA's neutron parametrisation |
| Oulu monitor normalisation | 0.0465355 | `spaceWeather.py` | `tools/deriveMonitorNormalisation.py`, days of 1996 to 2023 |
| Averaging time for future flights | 27 days | `spaceWeather.py` | synodic rotation of the Sun |
| Storm threshold | Kp = 5 | `geomagnetism.py` | Copeland 2019, DOT/FAA/AM-19/04 |
| Storm correction | R (1 - 0.54 exp(-R/2.9)) | `geomagnetism.py` | Adams, Letaw and Smart 1983, eq. 2 |
| Event detection threshold | 5 standard deviations | `solarParticleDose.py` | Placeholder |
| Range of spectral indices | 1.5 to 15 | `solarParticleDose.py` | Placeholder |
| Sex factors | 5.72, 5.20 and 5.46 µSv/h | `pilot.py` | Roy, Sarkar and Lee 2021 |
| Climb, descent, speed | 20 min, 25 min, 850 km/h | `flightPath.py` | medians of the 23 flights in EURADOS Report 2012-03 |
| Cruise levels | 300 to 370 | `flightPath.py` | Placeholder |
| Model uncertainty | 11 % | `calculator.py` | EURADOS Report 2012-03, section 4 |
| Dose limits | 20, 6 and 1 mSv | `report.py` | Directive 2013/59/Euratom |
