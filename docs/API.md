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
holds the time, position, altitude (feet), cutoff rigidity (GV), Kp and dose rates (µSv/h). solarCycleDoses holds the galactic dose (µSv) of the same path at
the mean activity of solar minima, of two whole cycles and of solar maxima, in a quiet geomagnetic field, and standardCodes the predictions of other codes (standardCodes.py). The columns
neutronsDoseRate and so on of the profile split the galactic dose rate by particle.

#### `FlightDose.effectiveDose(self)`

Effective dose of the flight (µSv): galactic plus solar particles.

#### `FlightDose.uncertainty(self)`

Standard uncertainty of the galactic dose (µSv) from the differences between models.

#### `FlightDose.personalDose(self)`

Estimate for the pilot's sex and, when given, height and weight (µSv): effective dose times the sex and size factors. None when
the sex is not given.

### `integrateOverFlight(doseRate, elapsedTime)`

Dose (µSv) from dose rates (µSv/h) at elapsed times (minutes), with the trapezoidal rule.

### `computeFlightDose(path, pilot=Pilot(), aircraftMass=defaultAircraftMass, wIndex=None, kpIndex=None, useLiveProtons=True, withComparisons=True)`

Computes the dose of a flight.

path is a FlightPath and aircraftMass the mass of the aircraft (tonnes; None for free air, as in code comparisons). wIndex (MV)
and kpIndex (0 to 9) replace the space weather data, and useLiveProtons switches the solar particle calculation.
withComparisons=False leaves out the doses over the solar cycle and of the standard codes, to save time. A source that
cannot be read leaves a note in the result instead of a silent assumption; without solar activity there is no result.

### `quietFieldDoses(path, quietCutoff, geometry, wIndices)`

Galactic doses (µSv) of a path in a quiet geomagnetic field at several values of the W-index (MV); quietCutoff is in GV. Computed at
every coarseStep-th point of the path, to save time.

### `standardCodeDoses(path, wIndex, cutoffRigidity)`

Predictions of standard codes for a path (list of dictionaries, see standardCodes.py), preceded by the galactic dose of this
calculator without the shielding of the aircraft, which the other codes do not include. wIndex is in MV and cutoffRigidity in GV.

### `cycleDoses(path, quietCutoff, geometry)`

Galactic doses (µSv) of a path at the mean solar activity of minima, whole cycles and maxima (quietCutoff in GV).

### `solarParticleRates(path, sampleTimes, cutoffRigidity)`

Solar particle dose rates (µSv/h) along a path, and a note (or None). The protons come from the live GOES files (last 7 days) or
from the GOES-19 archive. The rates are None when neither covers the whole flight.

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

## `src/aircrewdose/neutronMonitor.py`

Response of a sea-level neutron monitor to galactic and solar protons, which measures the energetic end of a solar particle spectrum.

The count rate of a standard monitor is N = Σ_i ∫ J_i(R) Y_i(R) dR above the cutoff rigidity, where
  - J_i is the flux of particle species i at the top of the atmosphere, per (m² s sr GV),
  - Y_i is the yield function, the counts per unit flux (m² sr), from table 1 of Mishev et al. 2013 with its correction (key mishev2016),
  - R is the rigidity (GV).

### `logInterpolate(x, xValues, yValues)`

Interpolates linearly in the logarithms of x and y; zero below the first value.

### `galacticFlux(kineticEnergy, modulation, restEnergy, chargePerNucleon)`

Galactic flux per (m² s sr GeV per nucleon), force-field approximation: J(T) = J_LIS(T + Φ) T (T + 2 m) / ((T + Φ)(T + Φ + 2 m)), where
- T is the kinetic energy per nucleon (GeV) and m the rest energy per nucleon (GeV),
- Φ is the modulation potential (converted from MV) times the charge per nucleon (GeV),
- J_LIS = 1.9e4 P^-2.78 / (1 + 0.4866 P^-2.51) is the interstellar proton flux (Usoskin et al. 2005,
  https://doi.org/10.1029/2005JA011250), with P = sqrt(E (E + 2 m)) in GV at the energy E.

### `galacticCountRate(modulation, cutoffRigidity=0.0)`

Count rate of the monitor from galactic cosmic rays (arbitrary but fixed normalisation) above a cutoff rigidity (GV).

### `modulationFromCounts(countRatio)`

Modulation potential (MV) at which the model gives a polar count rate countRatio times that of the 1996-1997 solar minimum.

### `solarIncrease(spectrum, modulation, cutoffRigidity=0.0)`

Relative increase of the count rate caused by solar protons with the given spectrum (solarParticleDose.SolarProtonSpectrum).

## `src/aircrewdose/paths.py`

Folders of the third-party codes and data (filled by tools/fetchData.sh) and of the cached downloads.

## `src/aircrewdose/pilot.py`

The person: what changes the dose from one crew member to another.

### `sizeExponents()`

Size exponents and their statistical uncertainties for weight added as frame, fat or muscle (bodySize/fitBodySize.py).

### `bodyParticleEffects()`

Size exponents of the dose from each kind of particle, for weight added as fat or muscle, with their statistical
uncertainties, in the cockpit spectrum at mid-latitudes (bodySize/studyShielding.py): a list of dictionaries with particle, share (of the dose of
the reference man), fat, fatUncertainty, muscle and muscleUncertainty (None when not simulated). Neutrons are followed by their energy bands when those have been simulated.

### class `Pilot()`

A crew member. sex is 'female', 'male' or None, height is in cm and weight in kg (both or neither, and with the sex). They only
give a second, personal estimate: the effective dose is defined for the reference bodies. pregnant selects the dose limit of the
unborn child in the report.

#### `Pilot.__post_init__(self)`

Refuses incomplete or impossible descriptions of a person.

#### `Pilot.sexFactor(self)`

Ratio of the sex-specific dose to the effective dose (dimensionless), or None when the sex is not given.

#### `Pilot.relativeSize(self)`

Mass over height relative to the reference body of the same sex (dimensionless), or None without height and weight.

#### `Pilot.sizeFactor(self)`

Ratio of the dose of this body to that of the reference body of the same sex, and its uncertainty: f = r^q, where
  - r is the relative size,
  - q is the size exponent. Above the reference size it is the middle between the exponents for fat and frame, because height and
    weight do not tell them apart, and half their difference is part of the uncertainty. Below it is the frame exponent.
Returns None without height and weight.

#### `Pilot.isOutsideSimulatedSizes(self)`

Whether the size factor extrapolates beyond the simulated bodies.

#### `Pilot.weightChangeEffect(self, tissue, addedWeight)`

Relative change of the dose, and its statistical uncertainty, when addedWeight (kg) of 'fat' or 'muscle' is added under the
skin at the same height: ((m + Δm) / m)^q - 1, with the exponent q of that tissue and the weight m.

#### `Pilot.powerLawChange(self, exponent, uncertainty, addedWeight)`

Relative change ((m + Δm) / m)^q - 1 and its uncertainty, for an exponent q with its uncertainty and an added weight Δm (kg).

#### `Pilot.particleChanges(self, addedWeight)`

Relative change of the dose from each kind of particle when addedWeight (kg) of fat or muscle is added: a list of dictionaries with
particle, and for each simulated tissue the change and its statistical uncertainty.

## `src/aircrewdose/plotStyle.py`

Colours and line styles of every figure of the project (listed in docs/MANUAL.md, "Plot conventions").

## `src/aircrewdose/report.py`

Text and dictionary forms of a result.

### `sizeDictionary(dose)`

Effect of the pilot's size: size factor with uncertainty, and the dose change (µSv, with uncertainty) for weightChange more fat or
muscle. None without height and weight.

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

Isotropic proton spectrum, a power law in rigidity that steepens at a break: J(R) = A R^(-γ) below R_b, and
J(R) = A R_b^(-γ) (R / R_b)^(-γ₂) above, where
  - J is the differential flux in rigidity, protons per (cm² s sr GV), and R the rigidity (GV),
  - amplitude A is the flux that the lower part has at 1 GV, in the units of J,
  - spectralIndex γ and highIndex γ₂ are the steepness below and above the break (dimensionless),
  - breakRigidity R_b is the break (GV). Without a highIndex the spectrum is a single power law.

#### `SolarProtonSpectrum.flux(self, rigidity)`

Differential flux (protons per (cm² s sr GV)) at rigidities in GV.

#### `SolarProtonSpectrum.integralFlux(self, rigidity)`

Flux (protons per (cm² s sr)) above rigidities in GV.

### `fluxPerRigidity(fluxPerEnergy, energy)`

Converts a proton flux per MeV to a flux per GV: it is multiplied by dE/dR = R / (E + m), in GeV per GV, and by 1000 MeV/GeV.

### `fitSpectrum(flux201, flux334, integral500)`

Spectrum through the background-subtracted GOES fluxes (units as in spaceWeather.goesProtons).

It passes through the 334 MeV point and the flux above 500 MeV, because protons below about 400 MeV hardly reach flight
altitudes; when there is no excess above 500 MeV, it passes through the 201 and 334 MeV points instead.

### `fitSpectrumWithMonitor(flux334, integral500, monitorIncrease, modulation, steepestSoFar=0.0)`

Spectrum with a break at the rigidity of 500 MeV protons, from three measurements: the flux at 334 MeV, the flux above 500 MeV (units
of spaceWeather.goesProtons, background subtracted) and the relative increase of the Oulu neutron monitor, which responds
to protons of several GeV. The flux above 500 MeV and the monitor fix the upper part, and the 334 MeV point the lower one.
modulation is the modulation potential (MV) that sets the galactic count rate of the monitor. steepestSoFar is a lower bound for the
index of the upper part, used when the increase is only an upper limit.

### `eventHours(protonTable)`

Background-subtracted fluxes of the hours that belong to a solar particle event (DataFrame like protonTable; empty when quiet).

The background of a channel is its median over the table, and its scatter 1.4826 times the median absolute deviation (the
standard deviation for normal noise). An hour belongs to an event when the 334 MeV channel exceeds its background by
detectionThreshold standard deviations. Fluxes above 500 MeV below the same threshold are taken as zero.

### `hourlySpectra(events, monitorCounts=None, surveyCountRate=None)`

Dictionary from each hour of an event (rows of eventHours) to its spectrum.

monitorCounts are the hourly counts of the Oulu monitor (Series, counts/s), including the day before the event, and surveyCountRate their
mean in the solar minimum of 1996-1997. The increase is taken over the mean of the 24 hours before the event. When it is below
smallestIncrease, that value is an upper limit, and the upper part is at least as steep as in the last hour with a measured increase,
because the spectra of solar events soften with time. Hours without an excess above 500 MeV, or without
monitorCounts, get the single power law through the satellite channels.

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

### class `MissingDayError(SpaceWeatherError)`

The GOES archive has no file for a day.

### `request(address, parameters=None)`

Downloads one address and returns the response of requests. A service that is busy (status 429 or 503) is asked again after the time it names, or
after the times of retryWaits. Raises SpaceWeatherError when the address cannot be read.

### `download(address, parameters=None)`

Text of one address (see request).

### `ouluCounts(start, end, resolution=60)`

Count rates of the Oulu neutron monitor (pandas Series, counts/s, indexed by the start of each interval in Coordinated
Universal Time) between two datetimes, averaged over resolution minutes. Periods that ended over 60 days ago are cached. Whole days are
requested, so that the service does not learn the time of a flight.

### `ouluSurveyCountRate()`

Mean count rate (counts/s) of the Oulu monitor in the solar minimum of 1996-1997, when the modulation potential was 400 MV.

### `monitorResponseCurve()`

PARMA's prediction for the Oulu monitor: W-index values (MV) and the count rates at them (hundreds of counts per hour).

### `wIndexFromCounts(ouluCountRate)`

PARMA's solar activity index (MV) at which the model predicts the measured count rate of the Oulu monitor (counts/s).

### `dailyWIndexTable()`

PARMA's own daily W-index (pandas Series, MV, indexed by date); days without data are left out.

The table marks the days with a ground-level event, when solar particles add to the count rate of the monitors and make the index too
low. On those days the index is at least the linear interpolation between the nearest unmarked days.

### class `SolarActivity()`

Solar activity index wIndex (MV) of a flight, and a sentence that names its source.

### `solarActivity(flightTime)`

Solar activity for a flight at the given time (Coordinated Universal Time): PARMA's own daily value where its table has one,
else the Oulu neutron monitor over the 24 hours around the flight (a full day, to average out the daily variation), or, for
flights later than the data, over the last solar rotation.

### `monthlyKp(year, month)`

Kp of one month (Series indexed by the start of the 3-hour intervals), from GFZ Potsdam. A whole month is requested, so that the
service does not learn the time of a flight. Months that ended over 60 days ago are cached.

### `kpIndices(times)`

Geomagnetic activity index Kp (0 to 9) at the given times (list of datetimes), from GFZ Potsdam. Times after the last value
get not-a-number, so that a caller can tell a quiet field from an unknown one.

### `goesProtons()`

Solar proton measurements of the last 7 days from the primary GOES satellite, as hourly means (pandas DataFrame indexed by
Coordinated Universal Time) with the columns
  - flux201: differential flux of 160 to 242 MeV protons (channel P9), protons per (cm² s sr MeV),
  - flux334: differential flux of 276 to 404 MeV protons (channel P10), same units,
  - integral500: flux of protons above 500 MeV, protons per (cm² s sr).

### `archivedProtonDay(day)`

GOES-19 proton fluxes of one past day as hourly means, with the columns of goesProtons. The mean of the two telescopes, which look
east and west, is taken. The archive appears after one day; the numbers are cached.

### `archiveListing(folder)`

List of the files in one monthly folder of the GOES archive (text of the page).

### `archivedProtons(start, end)`

Hourly GOES-19 proton fluxes from the day of start to the day of end (columns as in goesProtons). Days without a file in the
archive are left out; an archive that cannot be read raises SpaceWeatherError.

### `meanWIndex(years)`

Mean of PARMA's daily W-index (MV) over the days of the given years.

## `src/aircrewdose/standardCodes.py`

Predictions of standard aircrew dose codes for the same flight, computed on this computer.

  - CARI-7A, the code of the United States Federal Aviation Administration, through OpenCARI (key opencari2026), an independent
    implementation that agrees with the original program within 0.01 % at single points. It needs the data package of the FAA
    (tools/fetchData.sh --with-cari).
  - The median of the codes compared by the European Radiation Dosimetry Group (EURADOS Report 2012-03, key bottollier2012), for the
    airport pairs of that report.
Other codes, such as AVIDOS, EPCARD.Net and SIEVERT, only run as services of their operators, which would mean sending them the flight.

### `cariEngine()`

The CARI-7A engine, or None when its data package is not installed. Loading takes some seconds.

### `cariDose(path)`

CARI-7A doses of a path (list of dictionaries with name, effectiveDose and ambientDose in µSv, and a note), empty without the
package. Galactic cosmic rays only, outside the aircraft; the effective dose follows ICRP Publication 103, and in the second entry
ICRP Publication 60.

### `euradosMedian(path)`

Median dose of the codes in EURADOS Report 2012-03 for the same airport pair and direction, at solar minimum and maximum (a list
of two dictionaries like cariDose), or an empty list.

### `otherCodeDoses(path)`

Predictions of all available codes for a path (list of dictionaries with name, effectiveDose, ambientDose and note).

## `src/aircrewdose/webPage.py`

The calculator as a web page served on this computer only (address 127.0.0.1).

### `manualFigures()`

Addresses of the figures in the manual, relative to the manual.

### `manualPage()`

The manual (docs/MANUAL.md) as a web page: headings, tables, lists, bold text, code, figures, web addresses and paragraphs. Links to other files are shown as text.

### `doseFromRequest(request)`

Computes the result dictionary of the flight described by the form fields in request (a dictionary).

### class `CalculatorHandler(BaseHTTPRequestHandler)`

Serves the page (GET /) and the calculation (POST /dose, JSON in and out).

#### `CalculatorHandler.sendContent(self, status, contentType, content)`

Sends one response; content is a string, or bytes for a figure.

#### `CalculatorHandler.isLocal(self)`

Whether the request names this computer as its host.

#### `CalculatorHandler.do_GET(self)`

Serves the page, the manual and its figures.

#### `CalculatorHandler.do_POST(self)`

Computes one flight; problems with the input or the data sources are returned as a message.

#### `CalculatorHandler.log_message(self, *arguments)`

Keeps the terminal quiet.

### `serve(port)`

Serves the calculator until interrupted.

## `bodySize/bodyAnalysis.py`

Effective-dose-like quantities from the organ scores of bodyDose.cc.

The weighted dose of one body is E = Σ_T w_T H_T, where
  - w_T is the tissue weighting factor of ICRP Publication 103 (2007), table 3 (dimensionless),
  - H_T is the equivalent dose of tissue T (µSv, or pSv per particle fluence in cm²): the radiation-weighted energy deposited in it over its mass.
The effective dose of ICRP is the mean of E over the female and male reference bodies. Red bone marrow is taken as the spongiosa of the bones,
weighted with their marrow mass, and the bone surface as all the spongiosa, which simplifies the ICRP method.

### `organMasses(bodyFile)`

Mass (kg) of every organ number in a body written by buildBody.py.

### `marrowFractions(sex)`

Red marrow mass fraction of every organ number (zero outside the spongiosa), from the ICRP 110 spongiosa table.

### `weightedDose(scoreFiles, bodyFile, sex)`

Weighted dose of a body for each species (DataFrame: one row per batch of every score file, one column per species), in pSv per unit
of the flux in the spectrum file. The scatter of the rows gives the statistical uncertainty.

### `tissueDoses(scoreFiles, bodyFile, sex)`

Equivalent dose of every tissue, summed over the species (DataFrame: one row per batch, one column per tissue), in pSv per unit of the
flux in the spectrum file.

## `bodySize/buildBody.py`

Builds a voxel body of a chosen height and weight from an ICRP Publication 110 reference body (key icrp110), for bodyDose.cc.

The reference body is stretched along its axis to the height. The weight is then reached in one of two ways, which bracket real bodies:
  - girth: all tissues are scaled across the axis, so organs, muscle and fat grow or shrink together;
  - fat: adipose tissue is added under the skin below the head, one voxel at a time (only for bodies heavier than the stretched one).

### `readSlice(sliceFile, shape)`

Organ numbers [y][x] of one slice file: a header with the voxel counts along x, y and z, then the voxels, x changing fastest.

### `readReference(sex)`

Organ numbers [z][y][x] of a reference body, and its organ table: a dictionary from organ number to (medium, density in g/cm³).

### `bodyMass(organs, table, voxel)`

Mass (kg) of a voxel body; voxel holds the voxel sizes (mm).

### `buildBody(sex, height, weight, method)`

Returns the organ numbers [z][y][x], the voxel sizes (mm) and the mass (kg) of a body of the given height (cm) and weight (kg).
method says how the weight changes: girth scales all tissues, and fat and muscle add that tissue under the skin.

### `addLayer(organs, tissue, layerNumber)`

Adds one voxel of tissue (organ number) under the skin of the trunk, arms and legs, in the plane across the body axis. Square and
diamond neighbourhoods alternate with layerNumber, which keeps the layers round.

### `writeBody(outputFile, sex, organs, voxel)`

Writes the body for bodyDose.cc: a text header (voxel counts and sizes, then organ number, density and the mass fractions of 13
elements for every organ present) and, in a second file ending in .raw, one byte per voxel.

## `bodySize/checkReference.py`

Compares the reference bodies with the ICRP 116 effective dose coefficients (isotropic): single energies, and the cockpit spectrum.

### `sexAverage(name, eventCount, seeds)`

Weighted dose per batch, averaged over the two reference bodies, by species.

## `bodySize/drawBodies.py`

Draws the simulated bodies in three dimensions from the voxel files that bodyDose.cc reads, and writes docs/figures/bodies.png.

Every body is turned about its axis and seen from the front along parallel rays. The surface of each group of organs is where its smoothed occupancy (the
share of the neighbourhood that belongs to the group) first exceeds a threshold along a ray. The skin and the ribs are drawn translucent over the organs. The lower row shows the
voxels of one slice at the height of the kidneys, without smoothing. The bodies come from ICRP Publication 110 (key icrp110).

### `readBody(name)`

Organ numbers [z][y][x] of a body written by buildBody.py, from the toes up and from the front to the back, and its voxel sizes (mm).

### `turnBody(organs, voxel)`

Organ numbers [z][depth][right] on a grid of pixelSize across the axis, after the turn about the axis; the slices along the axis are kept.

### `surface(selected, sliceThickness, threshold=0.4)`

Depth (pixels, infinite where nothing is hit) and unit normals [up][right][3] of the surface of the selected voxels, seen along the depth axis.

### `surfaceInBox(selected, scale, threshold)`

The surface of the voxels in a box around them (see surface); scale is the thickness of the slices over pixelSize.

### `shade(colour, normals)`

Colour [up][right][3] of a matt surface under one lamp and diffuse light.

### `drawBody(name)`

Picture [up][right][3] of one body on a white background, its slice at the height of the kidneys (organ numbers) and the voxel sizes (mm).

### `colourSlice(organs)`

Colours [y][x][3] of the voxels of one slice.

### `main()`

Draws all the bodies at one scale, with their slices below.

## `bodySize/fitBodySize.py`

Fits how the dose changes with body size and writes data/bodySizeFactors.csv, which the calculator reads.

The ratio of the weighted dose of a body to that of the reference body of the same sex is modelled as f = (s / s_ref)^q, where
  - s is the mass over the height of the body (kg/cm), which measures its thickness,
  - s_ref is the same quantity for the ICRP reference body,
  - q is the size exponent (dimensionless, negative when a larger body is better shielded), fitted for each way of adding weight:
    all tissues together (frame), fat under the skin (fat) and muscle under the skin (muscle).
Both sexes share q, and each has its own free normalisation. Doses come from studyBodies.py, mid-latitude spectrum at 35 000 ft.

### `fitExponent(table, kind)`

Weighted least-squares size exponent of one kind of body: value, statistical uncertainty, chi-square and degrees of freedom.

## `bodySize/runSimulations.py`

Runs bodyDose for a list of bodies, spectra and seeds, several at a time, and skips the runs whose output exists.

### `runOne(job)`

Runs one job (body name, spectrum name, events, seed) and returns its score file.

### `runAll(jobs)`

Runs all the jobs, processCount at a time.

## `bodySize/studyBodies.py`

The bodies of the study: builds them, simulates them in the cockpit spectra, and writes bodyDoses and tissueDoses tables.
Usage: python studyBodies.py sizes|equator|extra|summary

Every ratio is taken to the reference body of the same sex. A body whose weight changes with its height at the same girth is 'girth'
scaled with the reference mass per length.

### `buildAll()`

Writes the missing body files and returns a table with the sex, height, mass and method of every body.

### `summarise(bodies, spectrum)`

Weighted dose rates (µSv/h) of every body in one spectrum, their ratios to the reference body with statistical uncertainties, and the
ratios for neutrons alone; and the ratios of the tissue doses.

## `bodySize/studyShielding.py`

How the dose from each particle changes with the weight of the body. Usage: python studyShielding.py particles|energies

particles fits the finished runs of studyBodies.py for each particle that enters the body and writes data/bodyParticleEffects.csv.
energies simulates neutrons alone in bands of energy, and writes data/neutronEnergyEffects.csv. Low-energy neutrons are stopped by tissue, while energetic
ones break up nuclei in it and make new particles; the bands show where one effect outweighs the other.

The numbers are the size exponents q of fitBodySize.py: the dose from a particle varies as (m / m_ref)^q at a given height, where
  - m is the weight of the body (kg) and m_ref that of the reference body,
  - q is negative when the extra tissue shields more than it adds in new particles.

### `simulatedDoses(spectrum)`

Weighted doses of every finished body in a spectrum, by batch (dictionary of DataFrames), and a table with the sex, height, mass and method of each.

### `exponents(doses, bodies, columns)`

Size exponents of weight added as fat and muscle for a group of species (None for all), with their uncertainties, and the dose of the reference man.

### `writeTable(rows, fileName)`

Writes (particle, exponents, dose of the reference man) rows with the share of each in the total, the largest dose of the table or the sum of the bands.

### `studyParticles()`

Fits every kind of particle in the mid-latitude spectrum.

### `studyEnergies()`

Runs and fits the energy bands of the neutrons in the mid-latitude spectrum.

## `studies/checkStormAgainstMonitors.py`

Checks the solar particle model against the neutron monitors in the ground-level enhancement of 11 November 2025.

The spectrum of every hour comes from the GOES-19 protons and the Oulu monitor. It then predicts the increase of the other monitors near sea
level, integrated over the event (% h), which is compared with the measured one (Mishev et al. 2026, table 1, key mishev2026). Oulu is
the only station that enters the spectrum.

## `studies/eastWest.py`

Eastbound against westbound flights, and the effect of the time of day. Writes studies/eastWest.csv, studies/dailyCycle.csv and docs/figures/eastWest.png.

The published flight profiles of EURADOS Report 2012-03 (key bottollier2012, data/euradosFlights.csv) contain four city pairs in both directions, with their own routes,
levels and durations. Their galactic doses are computed at the same solar activity, in a quiet magnetic field.

The daily cycle comes from the Oulu neutron monitor: cosmic rays arrive slightly more often from the direction that a place faces shortly after noon. The dose rate is multiplied by
1 + β ε(t), where
  - ε(t) is the mean relative deviation of the count rate from its 25-hour mean at the local solar time t of the aircraft (dimensionless),
  - β is the relative change of the dose rate per relative change of the count rate, from PARMA for a change of solar activity (dimensionless). The daily cycle involves more energetic particles than
    solar activity does, so β is, if anything, too large.
Not included: the small change of the magnetic shielding between day and night.

### `publishedPath(number)`

The published flight as a path that starts at 00:00 UTC on 20 March 2015 (an equinox; the date only selects the magnetic field).

### `dailyCycle()`

Mean relative deviation of the Oulu count rate in each hour of local solar time (Series indexed by the middle of the hour), and its scatter between the years.

### `doseResponse(path, wIndex)`

β for a path: relative change of the dose over the relative change of the Oulu count rate, for 10 MV around the given W-index.

### `timeOfDayEffect(path, doseRate, cycle, response)`

Relative change of the flight dose for take-offs at every full hour (UTC).

### `main()`

Computes the tables and draws the figure.

### `draw(table, cycle, shown)`

Doses of both directions, the daily cycle, and its effect on one city pair.

## `studies/figures.py`

Draws the figures of the solar and body size studies from their saved tables. Usage: python figures.py [solarCycle] [storms] [bodySize]

### `drawSolarCycle()`

Galactic dose of the shown route for every day since 1996, with the averages of the solar cycle.

### `drawStorms()`

Galactic and solar dose of the shown route by take-off time through the two storms.

### `drawSizeCurves(axes)`

Draws the dose of the simulated bodies relative to the reference body, against their relative size, with the fitted power laws.

### `drawParticleChanges(axes)`

Draws the change of the dose from each particle that enters a body of 80 kg when it gains 5 kg of fat or of muscle at the same height.

### `drawBodySize()`

Dose against body size, and its change with more fat or muscle for each particle, at 35 000 ft and middle latitudes.

## `studies/solarVariability.py`

Dose of the same flights at solar minimum, solar maximum and during the storms of November 2025 and January 2026.

The path of a route is the assumed one and stays the same, so that only the space weather changes. The galactic part follows the W-index of
PARMA (MV, higher at high solar activity) and the solar part the GOES-19 protons. Writes solarCycle.csv and stormFlights.csv next to
this file; the figures read those tables.

### `activityLevels()`

W-index (MV) of the reference (mean of the years 1997 to 2019, two whole solar cycles), of the solar minima and maxima, and of 2026.

### `solarCycleDoses()`

Galactic dose (µSv) of every route at the activity levels, in a quiet geomagnetic field.

### `stormDoses()`

Doses (µSv) of the routes for take-offs every three hours through both storms, with the recorded activity, Kp and protons.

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

Checks one commit message file (--message) or all the commits of a revision range (--range); returns 0 when they follow the rules, 1 when not, 2 without arguments.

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

## `website/buildModels.py`

Turns the dose models into tables that a web browser can read, for the web site version of the calculator.

Writes to website/site/data:
  - models.json: the axes of the tables, the constants of the calculation and the position of every table in models.bin,
  - models.bin: the tables as 32-bit floating point numbers,
  - cutoffs.bin: the cutoff rigidity grids (MV, unsigned 16-bit integers),
  - airports.json: the airports that have an ICAO or IATA code.
The dose rates are stored as natural logarithms on a grid of solar activity, cutoff rigidity and altitude.

### `parmaTable()`

Logarithm of the free-air dose rates of PARMA (µSv/h), [column][W-index][cutoff][altitude].

### `massTable()`

Effect of the aircraft at every mass: factor on the neutron dose, and loss of ambient dose per lost neutron dose.

### `cariTable(engine)`

Heliocentric potentials (MV) and the logarithm of the CARI-7A dose rates (µSv/h) at them, [quantity][potential][cutoff][altitude].

### `forbushFactors(engine, days)`

Daily factor of CARI-7A for the decreases of cosmic rays after solar storms, in thousandths; None without data.

### `hourlyForbushFactors(engine, days)`

The hourly factors, in thousandths, of the days on which they vary by more than hourlyVariation: a dictionary from the day to 24 values.

### `airportRows()`

Airports with an ICAO or IATA code: [ICAO code, IATA code, name, latitude, longitude, elevation in feet].

### `publishedFlights()`

The EURADOS flights: departure, arrival, end positions, duration (hours) and median doses (µSv).

### `main()`

Writes all the model files.

## `website/buildSite.py`

Puts the web site together in website/site: the page and manual of the installed calculator, with the calculation in the browser and the privacy notice of the web site.

Run website/buildModels.py and website/updateWeather.py first; they write the data files.

### `replaceOnce(text, pattern, replacement)`

Replaces the only match of a regular expression; raises ValueError when there is not exactly one.

### `main()`

Writes the page, the manual and the scripts.

## `website/compareWithInstalled.py`

Compares the web site version with the installed calculator on real flights with the recorded space weather; needs the network and the built site. Prints both doses.

### `main()`

Runs the comparison.

## `website/updateWeather.py`

Writes website/site/data/weather.json, the recorded space weather that the web site version of the calculator uses.

The page always loads the whole file, so that not even the server of the web site learns the date of a flight. It holds, with all times in Coordinated Universal Time,
  - wHourly: the solar activity index, after the end of the daily table of PARMA in models.json,
    from the Oulu neutron monitor for the hours from wHourlyStart (MV), and wForecast, the mean of the last solar rotation,
  - kp: the Kp index in thirds (0 to 27) of every 3-hour interval from kpStart, one character each (the character '0' plus the value, '~' without data),
  - protonHours: for every hour from protonStart, 0 without satellite data, 1 quiet, 2 with solar protons,
  - spectra: the proton spectrum of each hour with solar protons [amplitude, spectral index, break rigidity (GV), index above the break or null].

An earlier file is extended: past hours of protons stay as they are, except for the last refreshedDays days. --full starts from nothing.

### `readKp(start, end)`

Kp from GFZ Potsdam between two times, in thirds as text (see the module description).

### `kpText(previous, now)`

The whole Kp record, extending that of the previous file.

### `protonDays(days, now)`

State and spectra of the hours of the given archive days: a dictionary from the hour to None (quiet) or the spectrum. Each day is judged as for a flight on it: against the
background of the days before.

### `assessTable(table, hours, now)`

State of the given hours of a proton table (see protonDays). Hours whose spectrum cannot be found are left out: they count as not assessed.

### `protonRecord(previous, now)`

protonHours and spectra up to the last measurement.

### `hourlyActivity(models, tableEnd, now)`

Activity index (MV) of the hours after the table of PARMA, from the Oulu monitor over the 24 hours that end 12 hours later, or now, and the forecast.

### `main()`

Builds or extends the file.
