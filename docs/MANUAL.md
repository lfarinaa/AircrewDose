# Manual

## Installation
Run `tools/fetchData.sh` once. It downloads the third-party codes and data into `thirdParty/`, checks them, and builds the driver of the PARMA model (it needs `g++`, `git` and `unzip`). `pip install -e .` then installs the command `aircrewdose`. The option `--with-cari` also fetches the CARI-7A data package of the United States Federal Aviation Administration (FAA), which is only meant for comparisons.

## Usage
| Command | Result |
|---|---|
| `aircrewdose serve` | the calculator as a web page on this computer |
| `aircrewdose flight MAD JFK --time 2026-12-26T10:00` | dose of a flight on an assumed path; options `--duration` (hours), `--level` (flight level), `--mass` (tonnes), `--sex`, `--pregnant`, `--json` |
| `aircrewdose flight --path flown.csv` | dose of a flown path |
| `aircrewdose logbook flights.csv` | doses and total of many flights; columns `departure, arrival, time` and, optionally, `duration, level, mass` |

A path file has the columns `time` (ISO 8601, Coordinated Universal Time), `latitude` and `longitude` (degrees), and `altitude` (feet, pressure altitude). From Python, use `computeFlightDose` with `assumedFlightPath` or `readFlightPath`; the [API reference](API.md) lists every function.

## The model
The effective dose of a flight is the integral over time of the dose rate from galactic cosmic rays and from solar protons.

**Galactic cosmic rays.** The dose rate comes from PARMA 4.19 (PHITS-based Analytical Radiation Model in the Atmosphere; Sato 2015, 2016), a parametrisation of full Monte Carlo air showers. Its inputs are the solar activity index W (MV), the vertical cutoff rigidity (GV), and the pressure altitude, which is converted to atmospheric depth with the US Standard Atmosphere 1976, the definition of a flight level. The effective dose uses the coefficients of Publication 116 of the International Commission on Radiological Protection (ICRP) for isotropic radiation. In the cockpit the aircraft lowers the neutron flux, which PARMA describes as a function of the aircraft mass.

**Geomagnetic shielding.** The vertical cutoff rigidity is the lowest momentum per charge with which a particle from space reaches a place from the vertical. It is interpolated in the OpenCARI grids for 2015 to 2030, traced in the IGRF-14 field, and in PARMA's table for earlier dates. From Kp = 5 on, it is lowered by the storm correction of the CREME model (Adams et al. 1983).

**Solar activity.** PARMA's daily index is used where its table has the day. Later days use the Oulu neutron monitor: W is the index at which PARMA predicts the measured count rate. The ratio between the two instruments is fixed with the days of 1996 to 2023. On 1047 later days the index from the monitor differs from the table by a median of -1.4 MV (central 68 % from -6.0 to 4.5 MV), which is 0.7 % in the polar dose rate. Flights in the future use the mean of the last 27 days, one solar rotation.

**Solar particle events.** GOES proton fluxes at 334 MeV and above 500 MeV fix a power law in rigidity, which is folded with the dose responses of MAIRE+ (Hands et al. 2022) above the cutoff. An event is an hourly excess of five standard deviations at 334 MeV. The satellite files hold seven days; for older and future flights the result says that this part was not assessed. The directions of arrival are taken as isotropic, which can be wrong by a large factor in the first hour of an event.

**Assumed paths.** Without waypoints, the path is the great circle between the airports with a typical long-haul climb, cruise steps and descent. Airlines often fly longer and different routes, so a flown path is better. The cruise levels are placeholders, and short-haul flights should give `--level` and `--duration`.

## The person
The effective dose is defined for a reference person, and it is the quantity of the legal limits. The calculator therefore never changes it with personal data.

- **Sex** gives a second number. Roy, Sarkar and Lee (2021) found 5.72 µSv/h in a female and 5.20 µSv/h in a male reference body at 10 km, 5 % above and below the mean. This is one simulation at one location.
- **Pregnancy** shows the dose as a share of the 1 mSv limit for the unborn child.
- **Height and weight** are not inputs. No publication was found that gives their effect in the radiation field of a flight. Published corrections for body weight exist for external photons only, and photons give about 14 % of the dose (Madrid to New York).

## Uncertainty
The printed standard uncertainty is 11 %, the spread of 11 codes around their median in EURADOS Report 2012-03. It does not include the error of an assumed path.

## Plot conventions
Defined in `src/aircrewdose/plotStyle.py`: the colormap inferno is reserved for dose rates, solid blue lines are dose rates or doses, dashed grey lines are altitudes, cyan lines on a map are routes, and each particle species has its own colour.
