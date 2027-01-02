# Manual

## Installation
Run `tools/fetchData.sh` once. It downloads the third-party codes and data into `thirdParty/`, checks them, and builds the driver of the PARMA model. It needs `g++`, `git` and `unzip`. `pip install -e .` then installs the command `aircrewdose`. The option `--with-cari` also fetches the CARI-7A data package of the United States Federal Aviation Administration (FAA), which is only meant for comparisons.

## Usage
| Command | Result |
|---|---|
| `aircrewdose serve` | the calculator as a web page on this computer |
| `aircrewdose flight MAD JFK --time 2026-12-26T10:00` | dose of a flight on an assumed path; options `--duration` (hours), `--level` (flight level), `--mass` (tonnes), `--sex`, `--height` (cm), `--weight` (kg), `--pregnant`, `--json` |
| `aircrewdose flight --path flown.csv` | dose of a flown path |
| `aircrewdose logbook flights.csv` | doses and total of many flights; columns `departure, arrival, time` and, optionally, `duration, level, mass` |

A path file has the columns `time` (ISO 8601, Coordinated Universal Time), `latitude` and `longitude` (degrees), and `altitude` (feet, pressure altitude). From Python, use `computeFlightDose` with `assumedFlightPath` or `readFlightPath`; the [API reference](API.md) lists every function.

The page opens with an example flight, so the calculation can be tried at once. The result splits the dose by particle and lists the predictions of other codes. Each dotted name shows an explanation. The form also takes a dose reported by an employer and compares it with each code. The codes scatter by about 11 % (one standard deviation), so agreement makes a reported dose plausible but does not identify the code behind it.

## Web site version
The calculator is online at <https://lfarinaa.github.io/AircrewDose/>. The scripts in `website/` build this version of the page, which needs no installation. The calculation runs in the browser of the visitor, and any host of static files can serve it.

| Command | Result |
|---|---|
| `python website/buildModels.py` | writes the dose models as tables (1.9 MB), to be repeated when a model changes |
| `python website/updateWeather.py` | writes the space weather record since 1951 (0.25 MB), to be repeated regularly |
| `python website/buildSite.py` | writes the pages to `website/site/` |
| `python website/compareWithInstalled.py` | prints the results of both versions for ten flights |

The dose rates are interpolated in tables of solar activity, cutoff rigidity and altitude. On ten flights between 2015 and 2027 the galactic dose agreed with the installed calculator within 1 %, the solar dose within 0.1 % and CARI-7A within 1.5 %. The workflow `.github/workflows/website.yml` publishes the site on GitHub Pages. It updates the record once a day, in the morning (UTC). GitHub delays or leaves out some scheduled runs, so there are four attempts from 03:23 to 12:23, and an attempt stops early when the record is complete and younger than 12 hours. A source that cannot be read keeps its earlier values until a later run. A flight from the last day can therefore show the warning described in "Missing space weather data" until the next update. The first run extends the record in `website/startingWeather.json`. PARMA, MAIRE+ and the Neutron Monitor Database allow non-commercial use only, so the site must stay free and without advertisements.

GitHub hosts the site and stores the internet address of visitors for security purposes. All visitors load the same files with the complete record, so the server learns neither the flight nor its date.

## Privacy of the installed version
The calculation runs on the computer that serves the page. The flight, the personal data and the results are neither saved nor sent to other computers, and the page blocks connections to them. The calculator downloads public space weather in whole days or months from the Neutron Monitor Database, GFZ Potsdam and the United States National Oceanic and Atmospheric Administration. These services see the internet address of the computer and the days asked for. The downloads are kept in `cache/`.

## The model
The effective dose of a flight is the integral over time of the dose rate from galactic cosmic rays and from solar protons.

**Galactic cosmic rays.** The dose rate comes from PARMA 4.19 (PHITS-based Analytical Radiation Model in the Atmosphere; Sato 2015, 2016), a parametrisation of full Monte Carlo air showers. Its inputs are the solar activity index W (MV), the vertical cutoff rigidity (GV), and the pressure altitude, which is converted to atmospheric depth with the US Standard Atmosphere 1976, the definition of a flight level. The effective dose uses the coefficients of Publication 116 of the International Commission on Radiological Protection (ICRP) for isotropic radiation. In the cockpit the aircraft lowers the neutron flux, which PARMA describes as a function of the aircraft mass.

**Geomagnetic shielding.** The vertical cutoff rigidity is the lowest momentum per charge with which a particle from space reaches a place from the vertical. It is interpolated in the OpenCARI grids for 2015 to 2030, traced in the IGRF-14 field, and in PARMA's table for earlier dates. From Kp = 5 on, it is lowered by the storm correction of the CREME model (Adams et al. 1983).

**Solar activity.** PARMA's daily index is used where its table has the day. Later days use the Oulu neutron monitor: W is the index at which PARMA predicts the measured count rate. The ratio between the two instruments is fixed with the days of 1996 to 2023. On 1047 later days the index from the monitor differs from the table by a median of -1.4 MV (central 68 % from -6.0 to 4.5 MV), which is 0.7 % in the polar dose rate. Flights in the future use the mean of the last 27 days, one solar rotation.

**Solar particle events.** An event is an hourly excess of five standard deviations in the GOES protons at 334 MeV. The protons come from the live files (last seven days) or from the GOES-19 archive (from 7 April 2025); for earlier and for future flights the result says that this part was not assessed. The spectrum of each hour is a power law in rigidity that steepens at the rigidity of 500 MeV protons. The satellite gives the flux at 334 MeV and above 500 MeV, and the increase of the Oulu neutron monitor gives the steepness above, where the particles that reach flight altitude are. The response of the monitor to protons is that of Mishev et al. (2013). The spectrum above the cutoff is folded with the dose responses of MAIRE+ (Hands et al. 2022).

Satellite and Oulu data of the event of 11 November 2025 predict the increase of the other neutron monitors near sea level within a factor of 0.8 to 1.6 at cutoffs below 2 GV and 1.2 to 2.5 between 2 and 3 GV (`studies/checkStormAgainstMonitors.py`). Above 3 GV the prediction is too high, by a factor of 4 at 3.3 GV and more at 6 GV, where the solar dose is small. The directions of arrival are taken as isotropic, and the doses are hourly means, so the first minutes of an event can be stronger than given here.

On days with a ground-level event, solar particles also raise the count rate of the monitors, which would look like a quiet Sun. The solar activity of those days is therefore at least the interpolation between the days around the event.

**Other codes.** CARI-7A, the code of the United States Federal Aviation Administration, is run through OpenCARI for the same path, when its data package is installed (`tools/fetchData.sh --with-cari`). It covers galactic cosmic rays outside the aircraft, so it is listed next to the result of PARMA without the aircraft. It is also given with the older effective dose of ICRP Publication 60, which weights protons more. For the 23 airport pairs of EURADOS Report 2012-03 the published medians are shown as well; they belong to the routes and dates of that report and use the older definition.

**Assumed paths.** Without waypoints, the path is the great circle between the airports with a typical long-haul climb, cruise steps and descent. Airlines often fly longer and different routes, so a flown path is better. The cruise levels are placeholders, and short-haul flights should give `--level` and `--duration`.

### Mass of the aircraft

The mass of the aircraft enters only the neutron flux in the cockpit, which PARMA describes for an Airbus A340 of 245 t and scales with the mass. The calculator uses 245 t unless another mass is given. For a flight in an aircraft of 70 t this default gives an effective dose about 8 % too low, according to the same formula.

The menu "Aircraft type" of the page fills in a mass, which can still be edited. A flight usually takes place at a mass between the maximum take-off mass and the maximum landing mass, so the menu uses the mean of the two, rounded to 1 t. It gives 233 t for the A340-300, close to the 245 t of PARMA. The real mass depends on the load, the fuel and the variant of the aircraft. An error of 10 % in the mass changes the effective dose by at most about 1.5 %.

| Aircraft | Maximum take-off mass (t) | Maximum landing mass (t) | Mass in the menu (t) |
|---|---|---|---|
| Airbus A319 | 75.5 | 62.5 | 69 |
| Airbus A320 | 78 | 66 | 72 |
| Airbus A320neo | 79 | 66 | 73 |
| Airbus A321 | 93.5 | 77.8 | 86 |
| Airbus A321neo | 97 | 77.8 | 87 |
| Airbus A330-200 | 230 | 182 | 206 |
| Airbus A330-300 | 242 | 188 | 215 |
| Airbus A340-300 | 276 | 190 | 233 |
| Airbus A350-900 | 280 | 205 | 243 |
| Airbus A350-1000 | 322 | 236 | 279 |
| Airbus A380-800 | 560 | 386 | 473 |
| Boeing 737-700 | 70 | 58.6 | 64 |
| Boeing 737-800 | 79 | 66.3 | 73 |
| Boeing 737-900 | 85.1 | 71.3 | 78 |
| Boeing 737 MAX 8 | 82 | 66.3 | 74 |
| Boeing 747-400 | 396.8 | 260.3 | 329 |
| Boeing 747-8 | 447.7 | 312.1 | 380 |
| Boeing 757-200 | 115.6 | 92.2 | 104 |
| Boeing 767-300 | 158.7 | 136 | 147 |
| Boeing 777-200ER | 297 | 213 | 255 |
| Boeing 777-300ER | 351.5 | 251.3 | 301 |
| Boeing 787-8 | 228 | 172 | 200 |
| Boeing 787-9 | 254 | 193 | 224 |
| ATR 72-600 | 23 | 22.35 | 23 |
| CRJ900 | 37.421 | 33.34 | 35 |
| Embraer 170 | 34.2 | 32.8 | 34 |
| Embraer 175 | 38.79 | 34 | 36 |
| Embraer 190 | 50.3 | 43 | 47 |
| Embraer 195 | 50.79 | 45 | 48 |

The masses come from the open aircraft database [OpenAP](https://github.com/junzis/openap) (Sun et al. 2020), except those of the A350-1000 (type certificate data sheet EASA.A.151 of the European Union Aviation Safety Agency) and the ATR 72-600 (data sheet of the manufacturer).

### Missing space weather data
Recent measurements can be missing because they are not published yet or a source cannot be read. The calculator then uses an estimate, and a red warning above the result names it and asks to try again the next day.

| Missing data | Estimate |
|---|---|
| solar activity | the mean of the last 27 days (one rotation of the Sun) |
| Kp | the value in the forecast of the United States agency NOAA; without one, a quiet magnetic field, which makes the dose of a flight during a magnetic storm too low |
| solar protons | the last measurement, for up to 24 hours; after that the dose from solar particles is left out |

The solar activity comes from the end of PARMA's table when the installed version cannot read the Oulu monitor. Old gaps that will not be filled give a note instead of the warning.

### Flights in the future
- **Solar activity** is the mean of the last 27 days.
- **Kp** comes from NOAA's forecast, which gives a value for every three hours of about the next three days. It matters from Kp = 5 on: a storm then raises the dose from Madrid to New York by about 3 %. For later flights a quiet field is assumed, and a note says so. If the forecast is missing for a flight in the next two days, the red warning appears.
- **Solar particles** have no dose, because it cannot be predicted. The result shows NOAA's chance of a solar radiation storm of level S1 or stronger on the day of the flight. This level refers to protons above 10 MeV, and most of these storms add no dose at flight altitude.

The values of CARI-7A do not use the forecast.

## The person
The effective dose is defined for a reference person, and it is the quantity of the legal limits. The calculator therefore never changes it with personal data.

- **Sex** gives a second number. The Geant4 simulations of `bodySize/` give a dose 1.5 ± 1.1 % higher in the female than in the male reference body, so the calculator adds or subtracts 0.8 % from the effective dose. The breast adds 0.3 ± 0.6 % of the total to this difference; its tissue weight applies to both sexes. Published values of the female excess are
  - 0.3 % for neutrons and 0.7 % for photons, from the organ doses of ICRP Publication 116 in the cockpit spectrum of PARMA,
  - 2.6 ± 1.0 % on the surface of Mars (Ralha et al. 2024, https://arxiv.org/abs/2409.02001),
  - 2.2 % for the absorbed dose of the whole body in the International Space Station (Chesal et al. 2023, https://arxiv.org/abs/2303.05564), with bodies of another type,
  - 10 % at 10 km (Roy, Sarkar and Lee 2021, https://arxiv.org/abs/2112.07911), with bodies of a third type and a field that depends on the direction. The reason for this larger value is not known.
- **Pregnancy** shows the dose as a share of the 1 mSv limit for the unborn child.
- **Height and weight** also change only the second number. Their effect was simulated with Geant4 (`bodySize/`): the ICRP reference bodies, made taller, shorter, wider, or with more fat or muscle, in the cockpit spectrum of PARMA. The dose follows the weight over the height, relative to the reference body, to a small negative power. The effect is only a few percent, because extra tissue shields the organs but also produces secondary particles. Height and weight do not distinguish fat from a larger frame. For a heavier person the calculator uses the middle of the two effects, and their difference is part of the uncertainty.
- **5 kg more fat or muscle** shows the change when one of the two tissues is added at the same height, scaled down from simulated bodies that gain 25 to 50 kg. A drop-down list splits the change by the particle that enters the body. The dose varies as (m / m_ref)^q at a given height, where
  - m is the weight of the body (kg) and m_ref that of the reference body,
  - q is the size exponent (dimensionless), fitted as -0.094 ± 0.016 for fat, -0.087 ± 0.022 for muscle and -0.015 ± 0.012 for a body scaled as a whole. Fat and muscle have the same effect within the uncertainties.

The effect of extra tissue depends on the energy of the neutrons that enter the body. The table gives the change of the dose from each energy band for a body of 80 kg that gains 5 kg, with one standard deviation of the statistical uncertainty. The bands were simulated separately, in two runs of 200 000 neutrons per body.

| Neutron energy | Share of the neutron dose | 5 kg more fat | 5 kg more muscle |
|---|---|---|---|
| below 1 MeV | 7 % | -3.3 ± 0.8 % | -3.3 ± 0.9 % |
| 1 to 20 MeV | 30 % | -3.0 ± 0.3 % | -2.4 ± 0.4 % |
| 20 to 200 MeV | 39 % | +0.4 ± 0.6 % | -0.4 ± 0.5 % |
| above 200 MeV | 24 % | +2.1 ± 0.4 % | +2.1 ± 0.4 % |

Below 20 MeV the extra tissue shields the organs. Above 200 MeV the dose rises, as expected when neutrons break up nuclei in the tissue and make new particles close to the organs. The two effects largely cancel in the sum of all neutrons.

### The simulated bodies
<p align="center"><img src="figures/bodies.png" alt="Four of the simulated bodies in three dimensions with their bones and organs, and a slice of each at the height of the kidneys" width="900"></p>

The bodies are the adult reference phantoms of ICRP Publication 110, a woman and a man made from medical scans of real people. Each is a three-dimensional grid of small boxes (voxels), and every voxel belongs to one of about 140 organs and tissues with its own density and chemical composition. A voxel measures 1.8 x 1.8 x 4.8 mm in the woman (163 cm, 60 kg) and 2.1 x 2.1 x 8 mm in the man (176 cm, 73 kg). The figure is drawn by `bodySize/drawBodies.py` from the files that Geant4 reads. The surfaces in it are smoothed, and the slices show the voxels as they are, with the front of the body at the top.

The other bodies are made from these two.

| Change | Method | Bodies |
|---|---|---|
| height | all voxels are stretched along the body | 150 and 180 cm (woman), 160 and 195 cm (man) |
| whole body wider or thinner | all voxels are scaled across the body | 48, 85 and 110 kg (woman), 58, 100 and 130 kg (man) |
| more fat | fat is added under the skin below the head | 85 and 110 kg (woman), 99 and 129 kg (man) |
| more muscle | the muscles below the head grow outwards into the fat, and the same volume of fat is added under the skin, so that the amount of fat stays the same | 84 kg (woman), 102 kg (man) |

The particles of the cockpit spectrum arrive from all directions, and Geant4 follows them and the new particles they make through the body. The energy they leave in each organ gives its dose, and the tissue weighting factors of ICRP Publication 103 combine the organs.

### Simplifications of the simulations
**Added fat and muscle.** The body grows by a layer of even thickness under the skin of the trunk, arms and legs.

- For more fat, the layer is fat and lies on top of the fat that the body already has.
- For more muscle, the fat voxels nearest to the outside of the existing muscles become muscle, and the layer replaces that fat. The order from the inside is then muscle, fat, skin, as in a real body. All muscles grow by a similar thickness, while training enlarges some more than others. The organs and bones do not change.
- 5 kg correspond to a layer of about 3 mm. The simulated bodies have thicker layers, about 1.5 cm in the man of 99 kg, and the change for 5 kg is scaled down from them.
- About 40 % of the added surface is on the trunk and 60 % on the arms and legs. Real fat also collects at the belly and around the organs, which these bodies do not show.
- The size correction for a person heavier than the reference body uses the mean of the effect of added fat and that of a body scaled as a whole. The effect of muscle does not enter it.

**Surroundings and posture.** Only the body is simulated.

- The body is alone in vacuum. The cabin, the seat, the instruments, the fuel and other people are not in the simulation. The aircraft enters only through the cockpit spectrum of PARMA, for an aircraft of 245 t. PARMA changes only the neutrons: in this field an aircraft of 245 t lowers their dose by 22 %, the whole effective dose by 11 % and the ambient dose equivalent H*(10) by 17 %. The effect of the walls on protons, photons, electrons and muons is not included in any dose of the calculator, and the walls are not modelled as a structure.
- The body is straight, with the arms at the sides. The particles arrive equally from all directions, so it makes no difference whether it stands or lies. A sitting body has another shape. For another family of bodies, the dose in the sitting and the standing posture differed by about 1 % (Alves et al. 2016, https://doi.org/10.1088/0952-4746/36/4/885, abstract).
- In flight more particles come from above than from below. This is not included.

**Radiation field.** All bodies were simulated in one field, at 10.7 km (35 000 ft), a cutoff rigidity of 2 GV and a solar activity index of 70 MV. The same size correction is used for every route and date.

- The field contains neutrons, protons, muons, electrons, positrons and photons. Helium and heavier nuclei are missing, and the size correction is applied to their dose as well.
- The dose is weighted with the radiation weighting factor of the particle that enters the body, as in the definition of the effective dose.

**Accuracy.** In the same field, the mean of the two reference bodies agrees with the coefficients of ICRP Publication 116 within 2.1 ± 1.7 %. The largest deviations of a single particle type are 11 ± 7 % for photons, 9 ± 4 % for electrons and 8 ± 4 % for neutrons (`bodySize/checkReference.py`). The uncertainties given with the size effects are statistical. They do not include the simplifications listed here.

**Better bodies.** Published libraries have bodies of many heights and weights. The library of the University of Florida and the Memorial Sloan Kettering Cancer Center has 357 adults, whose weight changes mainly through fat under the skin (Dawson et al. 2025, https://doi.org/10.1088/1361-6560/ae1dc5). A version for military staff grows the muscle into the fat (Smither et al. 2025, https://www.osti.gov/pages/servlets/purl/2584501). No public download of these bodies was found in December 2026.

## Uncertainty
The printed standard uncertainty is 11 %, the spread of 11 codes around their median in EURADOS Report 2012-03. It applies to the galactic part and does not include the error of an assumed path. The solar particle part is known to a factor of about 2.

## Comparison with measurements
<p align="center"><img src="figures/measurements.png" alt="Calculated over measured dose of 49 flights, and measured and calculated dose rates against the cutoff rigidity" width="900"></p>

The ambient dose equivalent H*(10) can be measured in flight. `studies/compareWithMeasurements.py` compares it with this calculator (cockpit of an aircraft of 245 t) and with CARI-7A, which gives the dose outside the aircraft. No input was adjusted to the measurements. All of them were made with tissue-equivalent proportional counters.

| Measurements | Number | This calculator / measured | CARI-7A / measured | Scatter of the ratio |
|---|---|---|---|---|
| Canadian flights of 1998 and 1999 at 28 000 ft or higher (McCall 2000) | 49 flights | 0.94 ± 0.01 | 0.92 ± 0.02 | 11 % for both |
| German flights of 2007 and 2008 (Matthiä et al. 2014) | 29 dose rates | 0.99 ± 0.01 | 0.98 ± 0.02 | 8 % and 10 % |

- 44 of the 49 Canadian flights agree within 20 % (42 for CARI-7A). The statistical error of the counter is 18 % for 5 minutes, so about 2 % for a flight of 5 hours. Its calibration in single radiation beams differs by up to 15 % from the correction that the doses include. The German dose rates have errors of 6 to 17 %.
- **Both codes describe the measurements equally well within the uncertainties.** This calculator is slightly closer, but the order of the two depends on the mass of the aircraft: with 70 t or 400 t instead of 245 t, CARI-7A is closer to the German data. The real masses are not known.
- The aircraft matters for this calculator. Without it, the doses are 11 to 15 % above the measurements.
- 15 further Canadian flights stayed below 28 000 ft. On eight of them the mean ratio is 0.86 ± 0.05 (CARI-7A 0.84 ± 0.05), slightly lower than at airliner levels.
- The other seven belong to one trip to West and Central Africa in August 1999, and there both codes give about 40 % of the measured dose. The measurement is probably too high. The German dose rates at 33 000 ft, scaled down with the fall of the dose with depth that the same thesis measured, give 1.0 to 3.7 µSv on the six flights that differ most, where the counter gave 3.6 to 10 µSv. This calculator gives 0.9 to 3.2 µSv. The scaling extrapolates below the levels where the fall was measured. Why the counter read high is not known.
- The routes of the Canadian flights are not published, so great circles are assumed. Both codes use the mean solar activity of the month and a quiet magnetic field.
- Two German dose rates of 2015 (Mertens et al. 2016) are 15 % above this calculator and 11 to 14 % above CARI-7A. Three instruments on a research flight in 2017 (Ambrožová et al. 2020) gave 7.1, 7.9 and 7.4 µSv/h, and the codes give 7.6 and 6.8 µSv/h.

### Comparison with the reference flights of EURADOS
<p align="center"><img src="figures/eurados.png" alt="Dose of 23 reference flights over the median of 11 codes, at solar minimum and maximum" width="900"></p>

The European Radiation Dosimetry Group (EURADOS) published 23 flights with their routes, flight levels and times, and the route doses that 11 codes calculate for them (EURADOS Report 2012-03). `studies/compareWithEurados.py` computes them for the two dates of the report. The table gives the mean ratio of the calculated H*(10) to the median of the 11 codes, and the range over the flights.

| Date | This calculator / median | CARI-7A / median |
|---|---|---|
| 12 September 2007, solar minimum | 1.06 (1.01 to 1.11) | 1.07 (1.02 to 1.10) |
| 18 August 2000, solar maximum | 1.07 (1.03 to 1.14) | 1.02 (0.96 to 1.11) |

- The codes of the report scatter by 9 % around their median, and nearly all of their doses lie within 30 % of it. Both codes shown here are within that scatter on average. An automatic test checks this calculator against both limits (`testEuradosReferenceFlights`).
- This calculator gives the dose in the cockpit of an aircraft of 245 t. Its dose outside the aircraft is 25 % above the median, which is within the 30 % but outside the usual scatter.
- The median is a consensus of codes and not a measurement. The effective doses of the report follow the older ICRP Publication 60, so they are not compared.

### Limits of the comparisons
The effective dose cannot be measured. The measurements test the radiation field and its conversion to H*(10), and neither the personal estimate nor the solar particle dose.

## Eastbound and westbound flights
Published profiles exist for four city pairs in both directions (EURADOS Report 2012-03). At the same solar activity, the westbound flight gives 9 % more dose between Paris and San Francisco, 23 % more between Paris and Tokyo and 14 % more between Johannesburg and Sydney, because it takes 2 to 2.4 h longer. Between Paris and New York it gives 4 % less, although it takes 1.1 h longer. The published eastbound flight has a higher mean dose rate on its route and levels.

The count rate of the Oulu monitor varies by ± 0.25 % over the day, with the maximum near 15 h local solar time. The dose of a flight then changes by at most 0.6 % with the hour of departure (`studies/eastWest.py`). The assumed paths of the calculator use the same speed in both directions, so enter the real duration when it is known.

## Plot conventions
The styles are defined in `src/aircrewdose/plotStyle.py`. This calculator is drawn with solid blue lines or filled circles, and CARI-7A with dashed red lines or open triangles. The colormap inferno is reserved for dose rates, solid black lines are totals, dashed grey lines are altitudes, cyan lines on a map are routes, and each particle species has its own muted colour and dash pattern. Curves are drawn without filling. Every plot has a full frame with inward ticks and axis titles with units. The galactic part of a dose is dark blue and the solar part dark orange. Eastbound flights have dark blue circles and solid lines, and westbound flights have yellow diamonds and dashed lines. In the body size figure scaled bodies are grey circles, added fat is shown by purple squares and added muscle by teal triangles.
