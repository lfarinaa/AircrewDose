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
| Weighted dose rate of the female and male bodies | 4.106 and 4.044 µSv/h | `pilot.py` | Geant4 simulations of `bodySize/`, compared with published values in the manual |
| Climb, descent, speed | 20 min, 25 min, 850 km/h | `flightPath.py` | medians of the 23 flights in EURADOS Report 2012-03 |
| Cruise levels | 300 to 370 | `flightPath.py` | Placeholder |
| Model uncertainty | 11 % | `calculator.py` | EURADOS Report 2012-03, section 4 |
| Dose limits | 20, 6 and 1 mSv | `report.py` | Directive 2013/59/Euratom |
| Yield function of the neutron monitor | table 1 | `neutronMonitor.py` | Mishev, Usoskin and Kovaltsov 2013, with correction |
| Galactic flux at the top of the atmosphere | force field, 1.9e4 P^-2.78 / (1 + 0.4866 P^-2.51) | `neutronMonitor.py` | Usoskin et al. 2005 |
| Helium and heavier nucleons per proton | 0.3 | `neutronMonitor.py` | Usoskin et al. 2011 |
| Modulation potential in 1996-1997 | 400 MV | `neutronMonitor.py` | Mishev et al. 2013, section 3 |
| Cutoff rigidity of Oulu | 0.6 GV | `solarParticleDose.py` | Mishev et al. 2026, table 1 |
| Smallest increase of the monitor | 1 % | `solarParticleDose.py` | Placeholder |
| Years of solar minimum and maximum | 2008, 2009, 2019, 2020; 2000 to 2002, 2014, 2024, 2025 | `spaceWeather.py` | sunspot number, SILSO |
| Size exponents | `data/bodySizeFactors.csv` | `pilot.py` | `bodySize/fitBodySize.py` |
| Reference heights and weights | 163 cm, 60 kg; 176 cm, 73 kg | `pilot.py` | ICRP Publication 110 |
| Possible heights and weights | 120 to 230 cm, 30 to 250 kg | `pilot.py` | Placeholder |
| Waits before a busy service is asked again | 3, 10 and 30 s, at most 60 s | `spaceWeather.py` | Placeholder |
| Distance to match a published flight | 50 km | `standardCodes.py` | Placeholder |
| Daily variation above which hourly CARI-7A factors are kept | 0.05 | `website/buildModels.py` | Placeholder |
| Days of protons and of Kp read again at each update | 4 and 100 | `website/updateWeather.py` | Placeholder |
| Largest hourly deviation used for the daily cycle | 0.03 | `studies/eastWest.py` | Placeholder |
