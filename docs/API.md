# AircrewDose: API reference

Generated from the docstrings by `buildApiReference.py`; do not edit by hand. The user guide is [MANUAL.md](MANUAL.md).

## `src/aircrewdose/__init__.py`

Cosmic radiation dose of a flight: galactic cosmic rays with PARMA 4, solar particle events with MAIRE+, live space weather.

## `src/aircrewdose/__main__.py`

Runs the command line with python -m aircrewdose.

## `src/aircrewdose/airports.py`

Airport coordinates from the OurAirports table (public domain, https://ourairports.com/data/).

### class `Airport()`

One airport: its codes, name, latitude and longitude (degrees, north and east positive) and elevation (feet).

### `airportTable()`

Returns the OurAirports table (pandas DataFrame) without closed airports and heliports.

### `findAirport(code)`

Finds an airport by its International Civil Aviation Organization (ICAO, 4 letters) or International Air Transport
Association (IATA, 3 letters) code. Raises ValueError if there is none.

## `src/aircrewdose/calculator.py`

The dose of a flight: path, space weather and dose models put together.

### class `FlightDose()`

Result for one flight. galacticDose and solarDose are effective doses (µSv; solarDose is None when no satellite data cover the
flight), ambientDose the galactic ambient dose equivalent H*(10) (µSv), and profile a table with one row per time step. The table
holds the time, position, altitude (feet), cutoff rigidity (GV), Kp and dose rates (µSv/h).

#### `FlightDose.effectiveDose(self)`

Effective dose of the flight (µSv): galactic plus solar particles.

#### `FlightDose.uncertainty(self)`

Standard uncertainty of the galactic dose (µSv) from the differences between models.

#### `FlightDose.sexSpecificDose(self)`

Effective dose times the pilot's sex factor (µSv), or None when the sex is not given.

### `integrateOverFlight(doseRate, elapsedTime)`

Dose (µSv) from dose rates (µSv/h) at elapsed times (minutes), with the trapezoidal rule.

### `computeFlightDose(path, pilot=Pilot(), aircraftMass=defaultAircraftMass, wIndex=None, kpIndex=None, useLiveProtons=True)`

Computes the dose of a flight.

path is a FlightPath and aircraftMass the mass of the aircraft (tonnes; None for free air, as in code comparisons). wIndex (MV)
and kpIndex (0 to 9) replace the space weather data, and useLiveProtons switches the solar particle calculation. A source that
cannot be read leaves a note in the result instead of a silent assumption; without solar activity there is no result.

### `solarParticleRates(path, sampleTimes, cutoffRigidity)`

Solar particle dose rates (µSv/h) along a path, and a note (or None). The rates are None when the satellite files, which hold the
last 7 days, do not cover the whole flight.

## `src/aircrewdose/commandLine.py`

Command line: one flight, a logbook of flights, or the local web page.

### `buildParser()`

The argument parser with the subcommands flight, logbook and serve.

### `logbookDoses(logbookFile, pilot)`

Doses of all the flights in a logbook file (pandas DataFrame with the columns galacticDose, solarDose and effectiveDose, µSv).

### `main()`

Runs the command line.

## `src/aircrewdose/flightPath.py`

Flight paths: read from waypoints, or assumed from the departure and arrival airports.

### class `FlightPath()`

A flight sampled along its path.

departureTime is the take-off time (timezone-aware datetime, Coordinated Universal Time), elapsedTime the time since take-off
(minutes), latitude and longitude the position (degrees, north and east positive), altitude the pressure altitude (feet),
description a sentence that says where the path comes from, and assumed whether it is a guess from the airports.

#### `FlightPath.duration(self)`

Flight duration (hours).

#### `FlightPath.sampleTimes(self)`

Time of every sample (list of datetimes, Coordinated Universal Time).

### `toUnitVector(latitude, longitude)`

Unit vector(s) from the Earth's centre to a position given in degrees; the last axis holds x, y and z.

### `greatCircleDistance(startLatitude, startLongitude, endLatitude, endLongitude)`

Great-circle distance (km) between two positions (degrees).

### `interpolateGreatCircle(startLatitude, startLongitude, endLatitude, endLongitude, fraction)`

Positions (latitudes and longitudes, degrees) at the given fractions of the great circle between two positions.

The position is the spherical linear interpolation v(f) = [sin((1 - f) d) v0 + sin(f d) v1] / sin(d), where
  - v0 and v1 are the unit vectors of the start and the end,
  - f is the fraction of the distance covered (0 to 1),
  - d is the angle between v0 and v1 (radians).

### `sampleWaypoints(path, stepLength=2.0)`

Resamples a path every stepLength minutes (or slightly less): great circles and linear altitude between its waypoints.

### `assumedFlightPath(departureCode, arrivalCode, departureTime, duration=None, cruiseLevel=None)`

Assumes a path between two airports: the great circle, flown with the typical climb, cruise steps and descent.

departureCode and arrivalCode are ICAO or IATA airport codes and departureTime is the take-off time (Coordinated Universal
Time). duration (hours) defaults to the great-circle distance divided by the typical ground speed, which
already includes climb and descent. cruiseLevel (hundreds of feet) replaces the typical cruise steps by one level.
On flights too short for a full climb and descent, both are shortened and the peak altitude is lowered in proportion.

### `readFlightPath(csvFile)`

Reads a flown path from a CSV file with the columns time (ISO 8601, Coordinated Universal Time unless it has an offset),
latitude, longitude (degrees) and altitude (feet), one row per waypoint.

### `asUtc(time)`

Returns the datetime in Coordinated Universal Time; one without a time zone is taken to be in it already.

## `src/aircrewdose/galacticDose.py`

Dose rates from galactic cosmic rays with the PARMA 4 model (Sato 2015, https://doi.org/10.1371/journal.pone.0144679, and
Sato 2016, https://doi.org/10.1371/journal.pone.0160390).

### `cockpitGeometry(aircraftMass)`

PARMA's local geometry parameter in the cockpit of an aircraft of the given mass (tonnes): minus the mass in units of 100 t.

### `galacticDoseRates(wIndex, cutoffRigidity, altitude, geometry=freeAirGeometry)`

Dose rates from galactic cosmic rays at a list of conditions.

wIndex is PARMA's solar activity index (MV, higher when the Sun is more active), cutoffRigidity the vertical cutoff rigidity
(GV), altitude the pressure altitude (feet), and geometry PARMA's local geometry parameter. Returns a DataFrame with one row per
condition: the effective dose rate (ICRP Publication 116, isotropic, µSv/h) of each particle species and their sum
effectiveDose, the ambient dose equivalent rate H*(10) as ambientDose (µSv/h), and the count rate of a 6-tube NM64 neutron
monitor (hundreds of counts per hour).

## `src/aircrewdose/geomagnetism.py`

Geomagnetic shielding: the vertical cutoff rigidity, the lowest rigidity (momentum per charge, GV) at which a particle from
space reaches a location from the vertical.

### `readEpochGrid(epoch)`

Cutoff rigidities (GV) of one OpenCARI epoch on latitudes -90 to 90 and longitudes 0 to 360 (each pole is given the mean of the
nearest latitude circle, and longitude 360 repeats 0).

### `readParmaGrid()`

Cutoff rigidities (GV) of the PARMA table, on the same grid as readEpochGrid; used for flights before 2015.

### `cutoffGrid(decimalYear)`

Cutoff grid (GV) of a date, linear in time between the OpenCARI epochs, held at the last one, and PARMA's before 2015.

### `quietCutoffRigidity(latitude, longitude, decimalYear)`

Vertical cutoff rigidity (GV) of positions (degrees) in quiet geomagnetic conditions, bilinear in the 1 degree grid.

### `stormCutoffRigidity(quietCutoff, kpIndex)`

Lowers the cutoff rigidity during a geomagnetic storm.

From Kp = 5 the cutoff is the mean of the quiet value and the storm value of the CREME model, R (1 - 0.54 exp(-R / 2.9)), where
  - R is the quiet vertical cutoff rigidity (GV),
  - Kp is the planetary geomagnetic activity index (0 to 9).
Sources: Adams, Letaw and Smart (1983), NRL Memorandum Report 5099, eq. 2; the averaging is that of Copeland (2019),
DOT/FAA/AM-19/04, eqs. 8 and 9. The report prints the storm value without its leading factor R, which would raise the cutoff
near the poles during a storm; the form of the original source is used here.

## `src/aircrewdose/paths.py`

Folders of the third-party codes and data (filled by tools/fetchData.sh) and of the cached downloads.

## `src/aircrewdose/pilot.py`

The person: what changes the dose from one crew member to another.

### class `Pilot()`

A crew member. sex is 'female', 'male' or None; it only gives a second, sex-specific estimate. pregnant selects the dose limit
of the unborn child in the report. Height and weight are not inputs, because no published result gives their effect in the
cosmic-ray field of a flight (docs/MANUAL.md, section 'The person').

#### `Pilot.__post_init__(self)`

*No docstring yet.*

#### `Pilot.sexFactor(self)`

Ratio of the sex-specific dose to the effective dose (dimensionless), or None when the sex is not given.

## `src/aircrewdose/plotStyle.py`

Colours and line styles of every figure of the project (listed in docs/MANUAL.md, "Plot conventions").

## `src/aircrewdose/report.py`

Text and dictionary forms of a result.

### `resultDictionary(dose)`

The main numbers of a FlightDose as a dictionary that can be written as JSON (doses in µSv).

### `resultText(dose)`

A FlightDose as text for the terminal.

## `src/aircrewdose/solarParticleDose.py`

Dose rates from solar energetic particles: a proton spectrum from the GOES satellites folded with the atmospheric dose
responses of the MAIRE+ model (Hands et al. 2022, https://doi.org/10.1029/2022SW003155).

### `rigidityOf(energy)`

Rigidity (GV) of a proton of the given kinetic energy (MeV): sqrt(E² + 2 E m), with E in GeV and m the proton rest energy.

### class `SolarProtonSpectrum()`

Isotropic proton spectrum J(R) = A R^(-γ), where
- J is the differential flux in rigidity, protons per (cm² s sr GV),
- R is the rigidity (GV),
- amplitude A is the flux at 1 GV, in the units of J,
- spectralIndex γ is the steepness of the spectrum (dimensionless).

### `fluxPerRigidity(fluxPerEnergy, energy)`

Converts a proton flux per MeV to a flux per GV: it is multiplied by dE/dR = R / (E + m), in GeV per GV, and by 1000 MeV/GeV.

### `fitSpectrum(flux201, flux334, integral500)`

Spectrum through the background-subtracted GOES fluxes (units as in spaceWeather.goesProtons).

It passes through the 334 MeV point and the flux above 500 MeV, because protons below about 400 MeV hardly reach flight
altitudes; when there is no excess above 500 MeV, it passes through the 201 and 334 MeV points instead.

### `hourlySpectra(protonTable)`

Finds solar particle events in the hourly GOES fluxes and returns a dictionary from each event hour (Timestamp) to its spectrum.

The background of a channel is its median over the table, and its scatter 1.4826 times the median absolute deviation (the
standard deviation for normal noise). An hour belongs to an event when the 334 MeV channel exceeds its background by
detectionThreshold standard deviations. Fluxes above 500 MeV below the same threshold are taken as zero.

### `protonDoseResponse()`

Effective dose rate (µSv/h) per unit flux entering the atmosphere (protons per cm² and s), [altitude row][primary energy bin].

### `solarDoseRate(spectrum, cutoffRigidity, altitude)`

Effective dose rate (µSv/h) from solar protons at one location: Ė = Σ_k π · Φ_k · D_k(h), where
  - Φ_k is the flux of the spectrum in primary energy bin k, above the cutoff rigidity (protons per cm², s and sr),
  - π (sr) turns the isotropic flux into the number of protons that cross a horizontal square centimetre per second,
  - D_k(h) is the MAIRE+ dose response of bin k at the altitude h, linear between its tabulated altitudes (µSv/h per proton/(cm² s)).
cutoffRigidity is the vertical cutoff (GV) and altitude the pressure altitude (feet).

## `src/aircrewdose/spaceWeather.py`

Space weather for the time of a flight: solar activity from the Oulu neutron monitor, geomagnetic activity (Kp) from GFZ
Potsdam, and solar protons from the GOES satellites.

### class `SpaceWeatherError(RuntimeError)`

A space weather source could not be read or has no data for the requested time.

### `download(address, parameters=None)`

Downloads one address and returns its text; raises SpaceWeatherError when it cannot be read.

### `ouluCounts(start, end, resolution=60)`

Count rates of the Oulu neutron monitor (pandas Series, counts/s, indexed by the start of each interval in Coordinated
Universal Time) between two datetimes, averaged over resolution minutes. Periods that ended over 60 days ago are cached.

### `monitorResponseCurve()`

PARMA's prediction for the Oulu monitor: W-index values (MV) and the count rates at them (hundreds of counts per hour).

### `wIndexFromCounts(ouluCountRate)`

PARMA's solar activity index (MV) at which the model predicts the measured count rate of the Oulu monitor (counts/s).

### `dailyWIndexTable()`

PARMA's own daily W-index (pandas Series, MV, indexed by date); days without data are left out.

### class `SolarActivity()`

Solar activity index wIndex (MV) of a flight, and a sentence that names its source.

### `solarActivity(flightTime)`

Solar activity for a flight at the given time (Coordinated Universal Time): PARMA's own daily value where its table has one,
else the Oulu neutron monitor over the 24 hours around the flight (a full day, to average out the daily variation), or, for
flights later than the data, over the last solar rotation.

### `kpIndices(times)`

Geomagnetic activity index Kp (0 to 9) at the given times (list of datetimes), from GFZ Potsdam. Times after the last value
get not-a-number, so that a caller can tell a quiet field from an unknown one.

### `goesProtons()`

Solar proton measurements of the last 7 days from the primary GOES satellite, as hourly means (pandas DataFrame indexed by
Coordinated Universal Time) with the columns
  - flux201: differential flux of 160 to 242 MeV protons (channel P9), protons per (cm² s sr MeV),
  - flux334: differential flux of 276 to 404 MeV protons (channel P10), same units,
  - integral500: flux of protons above 500 MeV, protons per (cm² s sr).

## `src/aircrewdose/webPage.py`

The calculator as a web page served on this computer only (address 127.0.0.1).

### `doseFromRequest(request)`

Computes the result dictionary of the flight described by the form fields in request (a dictionary).

### class `CalculatorHandler(BaseHTTPRequestHandler)`

Serves the page (GET /) and the calculation (POST /dose, JSON in and out).

#### `CalculatorHandler.sendContent(self, status, contentType, content)`

Sends one response; content is a string.

#### `CalculatorHandler.do_GET(self)`

Serves the page.

#### `CalculatorHandler.do_POST(self)`

Computes one flight; problems with the input or the data sources are returned as a message.

#### `CalculatorHandler.log_message(self, *arguments)`

Keeps the terminal quiet.

### `serve(port)`

Serves the calculator until interrupted.

## `tools/checkCommitTrailers.py`

Checks commit messages against the rules for crediting AI assistance (the standard of the mplhep package and of the Linux kernel, Documentation/process/coding-assistants.rst):

- an AI is never a co-author: no "Co-authored-by:" trailer naming an AI (it asserts authorship and a copyright interest, and the work stays the human's);
- an AI never signs off: no "Signed-off-by:" naming an AI or a tool (it certifies the Developer Certificate of Origin, which only a human can);
- AI assistance is credited with "Assisted-by: <harness>:<model>", for example "Assisted-by: claude-code:claude-sonnet-5-5".

Use as a commit-msg hook (see CONTRIBUTING.md) or to audit history:

    python tools/checkCommitTrailers.py --message .git/COMMIT_EDITMSG      # one message, exit code 1 if it breaks a rule
    python tools/checkCommitTrailers.py --range origin/main..HEAD          # every commit in a range, listing the offenders

### `findProblems(message)`

The rules a commit message breaks, as a list of sentences (empty if it follows them).

### `main()`

*No docstring yet.*

## `tools/deriveMonitorNormalisation.py`

Derives the ratio between the Oulu neutron monitor and PARMA's prediction of it (spaceWeather.ouluNormalisation) from the days of
1996 to 2023, and checks the resulting solar activity index on the days from 2024 on, which are not used in the ratio.

### `dailyComparison(firstYear, lastDate)`

Oulu daily counts (counts/s) and PARMA's daily W-index (MV) on the days that have both.

## `tools/extractEuradosData.py`

Extracts the 23 flight profiles (Appendix 2) and the median route doses of the 11 codes (Figures 3.1a and 3.1b) from the PDF of
EURADOS Report 2012-03 into data/. The figures are vector graphics, so the doses are read from the marker coordinates and the grid
lines (0 to 110 µSv). Needs the package pymupdf. Usage: python tools/extractEuradosData.py report.pdf

### `toDegrees(text, hemisphere)`

Converts DDMMSS or DDDMMSS text to degrees, negative in the south and west.

### `readMedians(pageNumber)`

Median doses (µSv) of the 23 flights in the two panels of a figure page: solar minimum (upper) and maximum (lower).

### `axisValues(lines, markerHeights, zeroLine)`

Doses at the heights of the markers; the grid lines are 10 µSv apart and zeroLine is the height of 0 µSv.
