// The dose calculation of the web site version. It runs in the browser of the visitor and mirrors src/aircrewdose (Python); tests/test_website.py compares the two.
// Units: doses in µSv, dose rates in µSv/h, altitudes in feet, rigidities in GV, solar activity index and potentials in MV, angles in degrees unless noted.
"use strict";

const hourLength = 3600e3, dayLength = 24 * hourLength; // ms
const kilometresPerFoot = 0.3048e-3; // exact definition of the foot
const toRadians = Math.PI / 180;

/** Places a value on a sorted axis: the lower index and the weight of the upper neighbour. Values outside are held at the ends. */
function locate(axis, value) {
  if (!(value > axis[0])) return [0, 0];
  if (value >= axis.at(-1)) return [axis.length - 2, 1];
  let lower = 0, upper = axis.length - 1;
  while (upper - lower > 1) { const middle = (lower + upper) >> 1; if (axis[middle] <= value) lower = middle; else upper = middle; }
  return [lower, (value - axis[lower]) / (axis[upper] - axis[lower])];
}

/** Date text such as 2025-11-11 in the UTC time (ms since 1970). */
const parseDay = text => Date.parse(text + "T00:00:00Z");
const formatDay = time => new Date(time).toISOString().slice(0, 10);
const formatHour = time => new Date(time).toISOString().slice(0, 16).replace("T", " ");

/**
 * Prepares the calculation. models, weather and airports are the contents of the JSON files, tables the numbers of models.bin (Float32Array)
 * and cutoffs those of cutoffs.bin (Uint16Array). Returns the function (fields, now) => result, with the form fields of the page and the present time (ms).
 */
function createCalculator(models, weather, airports, tables, cutoffs) {
  const axes = models.axes;

  /** exp of the interpolated logarithm in a table [column][activity][cutoff][altitude], for one column. */
  function doseRate(name, activityAxis, column, activity, cutoff, altitude) {
    const { offset, shape } = models.layout[name], [i, iWeight] = locate(activityAxis, activity), [j, jWeight] = locate(axes.cutoff, cutoff), [k, kWeight] = locate(axes.altitude, altitude);
    let logarithm = 0;
    for (const [di, wi] of [[0, 1 - iWeight], [1, iWeight]]) for (const [dj, wj] of [[0, 1 - jWeight], [1, jWeight]]) for (const [dk, wk] of [[0, 1 - kWeight], [1, kWeight]])
      logarithm += wi * wj * wk * tables[offset + (((column * shape[1] + i + di) * shape[2] + j + dj) * shape[3]) + k + dk];
    return Math.exp(logarithm);
  }

  /** Effect of the aircraft: the factor on the neutron dose, and the lost ambient dose per lost neutron dose. mass is in tonnes. */
  function aircraftEffect(mass) {
    const { offset, shape } = models.layout.mass, [index, weight] = locate(axes.mass, mass);
    return [0, 1].map(row => (1 - weight) * tables[offset + row * shape[1] + index] + weight * tables[offset + row * shape[1] + index + 1]);
  }

  /** Dose rates from galactic cosmic rays at one point, by particle, with their sum and the ambient dose. aircraft is null outside an aircraft. */
  function galacticRates(wIndex, cutoff, altitude, aircraft) {
    const rates = {};
    models.columns.forEach((name, column) => { rates[name] = doseRate("parma", axes.wIndex, column, wIndex, cutoff, altitude); });
    if (aircraft) {
      const lost = rates.neutrons * (1 - aircraft[0]);
      rates.neutrons -= lost; rates.ambientDose -= aircraft[1] * lost;
    }
    rates.effectiveDose = models.columns.reduce((sum, name) => name === "ambientDose" ? sum : sum + rates[name], 0);
    return rates;
  }

  /** Vertical cutoff rigidity in a quiet magnetic field, bilinear in the 1 degree grids and linear between their epochs (geomagnetism.py). */
  function quietCutoff(latitude, longitude, year) {
    const epochs = models.cutoffEpochs, row = Math.min(Math.floor(latitude + 90), 179), east = ((longitude % 360) + 360) % 360, column = Math.min(Math.floor(east), 359);
    const rowWeight = latitude + 90 - row, columnWeight = east - column;
    const inGrid = grid => { const at = (r, c) => cutoffs[(grid * 181 + r) * 361 + c] / 1000;
      return (1 - rowWeight) * ((1 - columnWeight) * at(row, column) + columnWeight * at(row, column + 1)) + rowWeight * ((1 - columnWeight) * at(row + 1, column) + columnWeight * at(row + 1, column + 1)); };
    if (year < epochs[0]) return inGrid(0); // the grid of PARMA
    const [index, weight] = locate(epochs, year);
    return (1 - weight) * inGrid(index + 1) + weight * inGrid(index + 2);
  }

  /** Cutoff rigidity in a storm, from Kp = 5 (geomagnetism.py, stormCutoffRigidity, with the sources). */
  const stormCutoff = (cutoff, kp) => kp >= 5 ? cutoff * (1 - 0.27 * Math.exp(-cutoff / 2.9)) : cutoff;
  /** The same in CARI-7A, which rounds Kp and uses another form (Copeland 2019, DOT/FAA/AM-19/04, eqs. 8 and 9). */
  const cariStormCutoff = (cutoff, kp) => Math.round(kp) >= 5 ? (cutoff + 1 - 0.54 * Math.exp(-cutoff / 2.9)) / 2 : cutoff;

  // ---- Space weather

  const longestHold = 24, recentDays = 4, forecastExpected = 2; // Placeholder: hours that the last proton measurement is used for, days for which missing data can still arrive (updateWeather.py, refreshedDays), and days ahead for which a forecast must exist

  /** Kp at a time, or null when it is unknown. */
  function kpAt(time) {
    const code = weather.kp.charCodeAt(Math.floor((time - parseDay(weather.kpStart)) / (3 * hourLength)));
    return code >= 48 && code <= 48 + 27 ? (code - 48) / 3 : null;
  }

  /** Kp at a time in the three-day forecast of NOAA, or null outside it. */
  function forecastKpAt(time) {
    if (!weather.kpForecast) return null;
    const [start, values] = weather.kpForecast;
    return values[Math.floor((time - Date.parse(start + "Z")) / (3 * hourLength))] ?? null;
  }

  /** NOAA's chance (%) of a solar radiation storm on each day of a future flight, or null. */
  function stormChances(path, now) {
    const chances = weather.stormChances || {}, days = [...new Set(path.map(point => formatDay(point.time)))].filter(day => day in chances);
    return path[0].time > now && days.length ? Object.fromEntries(days.map(day => [day, chances[day]])) : null;
  }

  /** Solar activity index of a flight, the sentence that names its source, and whether it is an estimate for a past flight without data (spaceWeather.py, solarActivity). */
  function solarActivity(time, now) {
    const daily = models.wDaily[Math.floor((time - parseDay(models.wStart)) / dayLength)];
    if (daily !== undefined && daily !== null) return { wIndex: daily / 10, source: `daily solar activity table of PARMA for ${formatDay(time)}` };
    const hourly = weather.wHourly[Math.floor((time - parseDay(weather.wHourlyStart)) / hourLength)];
    if (hourly !== undefined && hourly !== null) return { wIndex: hourly, source: `Oulu neutron monitor, 24 hours around ${formatHour(time)} UTC` };
    if (time < parseDay(weather.wHourlyStart)) throw new Error("There is no solar activity record for this date. The record starts in 1951.");
    return { wIndex: weather.wForecast, isMissing: time <= now && (hourly === undefined || time > now - recentDays * dayLength), source: `Oulu neutron monitor, mean of the last 27 days, taken as the ${time <= now ? "estimate" : "forecast"}` };
  }

  // ---- Solar particles (solarParticleDose.py)

  const rigidityOf = energy => Math.sqrt((energy / 1000) ** 2 + 2 * energy / 1000 * models.protonMass); // energy in MeV
  const binRigidities = Array.from({ length: 51 }, (_, index) => rigidityOf(10 ** (0.1 * index + 1))); // the energy bins of MAIRE+

  /** Protons per (cm² s sr) above a rigidity, for a power law with an optional break. */
  function integralFlux([amplitude, lowIndex, breakRigidity, highIndex], rigidity) {
    if (highIndex === null) return amplitude / (lowIndex - 1) * rigidity ** (1 - lowIndex);
    const atBreak = amplitude * breakRigidity ** -lowIndex, above = atBreak * breakRigidity / (highIndex - 1) * (Math.max(rigidity, breakRigidity) / breakRigidity) ** (1 - highIndex);
    const start = Math.min(rigidity, breakRigidity), exponent = 1 - lowIndex;
    return above + (Math.abs(exponent) < 1e-9 ? amplitude * Math.log(breakRigidity / start) : amplitude * (breakRigidity ** exponent - start ** exponent) / exponent);
  }

  /** Effective dose rate from solar protons at one point: the flux in each energy bin times the response of MAIRE+. */
  function solarDoseRate(spectrum, cutoff, altitude) {
    const { offset, shape } = models.layout.solarResponse, [row, weight] = locate(axes.solarAltitude, altitude * kilometresPerFoot);
    const above = binRigidities.map(rigidity => integralFlux(spectrum, Math.max(rigidity, cutoff)));
    let rate = 0;
    for (let bin = 0; bin < shape[1]; bin++) {
      const at = offset + row * shape[1] + bin;
      rate += (above[bin] - above[bin + 1]) * ((1 - weight) * tables[at] + weight * tables[at + shape[1]]);
    }
    return Math.PI * rate;
  }

  /** Solar particle dose rates along the path, or null when they cannot be assessed, a note or null, and for missing data that can still arrive the words for the warning. */
  function solarRates(path, storedCutoffs, now) {
    const start = parseDay(weather.protonStart), lastHour = weather.protonHours.length - 1, hourOf = time => Math.floor((time - start) / hourLength), last = hourOf(Math.min(path.at(-1).time, now));
    if (path[0].time > now) return [null, "The dose of a solar particle event cannot be predicted, so the result of this future flight does not include one."];
    if (path[0].time < start) return [null, `The solar particle dose was not assessed: the proton archive in use starts on ${weather.protonStart}.`];
    const isMeasured = hour => hour <= lastHour && weather.protonHours[hour] !== "0";
    /** The hour itself or the last measured one before it, or -1 when that is more than longestHold hours earlier. */
    const measuredHour = hour => { for (let earlier = hour; earlier >= Math.max(0, hour - longestHold); earlier--) if (isMeasured(earlier)) return earlier; return -1; };
    const missing = path.map(point => hourOf(point.time)).filter(hour => hour <= last && !isMeasured(hour));
    if (missing.length && missing[0] < hourOf(now) - recentDays * 24 && missing[0] <= lastHour) return [null, "The solar particle dose was not assessed: satellite or neutron monitor data are missing during the flight."];
    if (path.some(point => measuredHour(Math.min(hourOf(point.time), last)) < 0)) return [null, null, "the dose from solar particles is not included"];
    const rates = path.map((point, index) => {
      const spectrum = weather.spectra[new Date(start + measuredHour(Math.min(hourOf(point.time), last)) * hourLength).toISOString().slice(0, 13)];
      return spectrum ? solarDoseRate(spectrum, storedCutoffs[index], point.altitude) : 0;
    });
    return [rates, path.at(-1).time > now ? "The flight has not landed yet, so the last satellite measurement is held until landing." : null, missing.length ? `solar particles are taken from the last measurement (${formatHour(start + measuredHour(missing[0]) * hourLength)} UTC)` : null];
  }

  // ---- Path (flightPath.py)

  function findAirport(code) {
    const wanted = (code || "").trim().toUpperCase(), found = wanted && airports.find(airport => airport[wanted.length === 3 ? 1 : 0] === wanted);
    if (!found) throw new Error(`No airport with the code '${wanted}'`);
    return { name: found[2], latitude: found[3], longitude: found[4], elevation: found[5] };
  }

  const toVector = ({ latitude, longitude }) => [Math.cos(latitude * toRadians) * Math.cos(longitude * toRadians), Math.cos(latitude * toRadians) * Math.sin(longitude * toRadians), Math.sin(latitude * toRadians)];

  /** Angle between two positions (radians). */
  function angleBetween(start, end) {
    const a = toVector(start), b = toVector(end), cross = Math.hypot(a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]);
    return Math.atan2(cross, a[0] * b[0] + a[1] * b[1] + a[2] * b[2]);
  }

  /** Position at a fraction of the great circle between two positions. */
  function alongGreatCircle(start, end, fraction) {
    const angle = angleBetween(start, end);
    if (angle < 1e-9) return { latitude: start.latitude, longitude: start.longitude };
    const a = toVector(start), b = toVector(end), [x, y, z] = a.map((value, axis) => (Math.sin((1 - fraction) * angle) * value + Math.sin(fraction * angle) * b[axis]) / Math.sin(angle));
    return { latitude: Math.asin(Math.max(-1, Math.min(1, z))) / toRadians, longitude: Math.atan2(y, x) / toRadians };
  }

  /** Points every 2 minutes or slightly less between the waypoints; elapsed is in minutes. */
  function samplePath(waypoints, startTime) {
    const points = [];
    for (let index = 0; index < waypoints.length - 1; index++) {
      const from = waypoints[index], to = waypoints[index + 1], steps = Math.max(1, Math.ceil((to.elapsed - from.elapsed) / 2)), isLast = index === waypoints.length - 2;
      for (let step = 0; step < steps + (isLast ? 1 : 0); step++) {
        const fraction = step / steps, elapsed = from.elapsed + fraction * (to.elapsed - from.elapsed);
        points.push({ ...alongGreatCircle(from, to, fraction), elapsed, altitude: from.altitude + fraction * (to.altitude - from.altitude), time: startTime + elapsed * 60e3 });
      }
    }
    return points;
  }

  /** The assumed path between two airports: great circle, typical climb, cruise steps and descent. */
  function assumedPath(fields) {
    const departure = findAirport(fields.departure), arrival = findAirport(fields.arrival), distance = angleBetween(departure, arrival) * models.earthRadius;
    if (distance < 1) throw new Error("The departure and arrival airports are the same");
    const startTime = Date.parse(fields.time + "Z"), duration = Number(fields.duration) ? 60 * Number(fields.duration) : 60 * distance / models.groundSpeed, level = Number(fields.level);
    if (Number.isNaN(startTime)) throw new Error("Give the take-off time");
    const scale = Math.min(1, duration / (models.climbTime + models.descentTime)), climb = models.climbTime * scale, descent = models.descentTime * scale;
    const levels = models.cruiseLevels.map(typical => level || typical);
    let profile = scale < 1 ? [[0, departure.elevation], [climb, 100 * levels[0] * scale], [duration, arrival.elevation]]
      : [[0, departure.elevation], ...models.cruiseProgress.map((progress, index) => [climb + progress * (duration - climb - descent), 100 * levels[index]]), [duration, arrival.elevation]];
    profile = profile.filter(([elapsed], index) => index === 0 || elapsed > profile[index - 1][0]);
    return { points: samplePath(profile.map(([elapsed, altitude]) => ({ ...alongGreatCircle(departure, arrival, elapsed / duration), elapsed, altitude })), startTime),
      description: `Assumed great-circle path from ${departure.name} to ${arrival.name}, ${distance.toFixed(0)} km in ${(duration / 60).toFixed(1)} h at ${level ? "flight level " + level.toFixed(0) : "typical cruise levels"}` };
  }

  /** A flown path from the text of a CSV file with the columns time, latitude, longitude and altitude. Times without an offset are UTC. */
  function flownPath(text) {
    const rows = text.replace(/^\uFEFF/, "").split(/\r?\n/).filter(line => line.trim()).map(line => line.split(",").map(cell => cell.trim().replace(/^"(.*)"$/, "$1"))), titles = rows.shift() || [];
    const columns = ["time", "latitude", "longitude", "altitude"].map(name => titles.indexOf(name));
    if (columns.includes(-1)) throw new Error("The path file needs the columns time, latitude, longitude and altitude");
    const waypoints = rows.map(row => { const [time, latitude, longitude, altitude] = columns.map(column => row[column] || "NaN");
      const isoTime = time.replace(" ", "T"), full = /T/.test(isoTime) ? isoTime : isoTime + "T00:00"; 
      return { time: Date.parse(/(Z|[+-]\d\d:?\d\d)$/.test(full) ? full : full + "Z"), latitude: Number(latitude), longitude: Number(longitude), altitude: Number(altitude) }; });
    if (waypoints.length < 2 || waypoints.some(point => Object.values(point).some(Number.isNaN))) throw new Error("The path file needs at least two complete rows");
    if (waypoints.some((point, index) => index && point.time <= waypoints[index - 1].time)) throw new Error("The times of the path file must increase");
    if (waypoints.some(point => Math.abs(point.latitude) > 90 || Math.abs(point.longitude) > 360)) throw new Error("Latitudes must be within -90 to 90 degrees and longitudes within -180 to 360");
    if (Math.max(...waypoints.map(point => point.altitude)) < 1000) throw new Error("Altitudes must be in feet; the highest one is below 1000 (are they flight levels?)");
    const startTime = waypoints[0].time;
    return { points: samplePath(waypoints.map(point => ({ ...point, elapsed: (point.time - startTime) / 60e3 })), startTime), description: `Path of ${waypoints.length} waypoints` };
  }

  // ---- The person (pilot.py)

  /** Checks the description of the person and returns the sex and size factors, or null without the sex. */
  function personFactors(sex, height, weight) {
    if (Boolean(height) !== Boolean(weight)) throw new Error("Give both the height and the weight, or neither");
    if (!sex) { if (height) throw new Error("The height and weight need the sex, because each sex has its own reference body"); return null; }
    const person = { sexFactor: models.sexFactors[sex], size: null, isOutside: false };
    if (!height) return person;
    const [lowHeight, highHeight] = models.possibleHeights, [lowWeight, highWeight] = models.possibleWeights;
    if (height < lowHeight || height > highHeight || weight < lowWeight || weight > highWeight) throw new Error("The height must be in cm and the weight in kg");
    const [referenceHeight, referenceWeight] = models.referenceSizes[sex], relative = (weight / height) / (referenceWeight / referenceHeight), { frame, fat } = models.sizeExponents;
    const [exponent, uncertainty] = relative > 1 ? [(frame[0] + fat[0]) / 2, Math.sqrt((frame[1] ** 2 + fat[1] ** 2) / 4 + ((frame[0] - fat[0]) / 2) ** 2)] : frame;
    const factor = relative ** exponent, ratio = (weight + models.weightChange) / weight, changes = {};
    const change = (power, error) => [ratio ** power - 1, Math.abs(Math.log(ratio)) * error * ratio ** power], tissues = ["fat", "muscle"];
    for (const tissue of tissues) if (models.sizeExponents[tissue]) { const [relativeChange, relativeUncertainty] = change(...models.sizeExponents[tissue]); changes[tissue] = { relative: relativeChange, relativeUncertainty }; }
    const particleEffects = models.bodyParticleEffects.map(row => ({ particle: row.particle, ...Object.fromEntries(tissues.filter(tissue => row[tissue] != null).map(tissue => [tissue, change(row[tissue], row[tissue + "Uncertainty"])])) }));
    person.size = { height, weight, factor, factorUncertainty: factor * Math.abs(Math.log(relative)) * uncertainty, weightChange: models.weightChange, particleEffects, changes };
    person.isOutside = relative < models.simulatedSizeRange[0] || relative > models.simulatedSizeRange[1];
    return person;
  }

  // ---- Other codes (standardCodes.py)

  /** CARI-7A from tables of its dose rates: the potential of the month and its daily factor for solar storms. */
  function cariDoses(path, integrate, quietCutoffs, kps) {
    if (!models.cari) return [];
    const [startYear, startMonth] = models.cari.start.split("-").map(Number), potentials = models.cari.potentials, firstDay = parseDay(models.wStart);
    let isHeld = false, isQuiet = false;
    const conditions = path.map(point => { const date = new Date(point.time), month = (date.getUTCFullYear() - startYear) * 12 + date.getUTCMonth() + 1 - startMonth, factor = models.cari.forbush[Math.floor((point.time - firstDay) / dayLength)];
      isHeld ||= month >= potentials.length; isQuiet ||= !factor;
      const hourly = models.cari.forbushHourly[formatDay(point.time)], used = hourly ? hourly[date.getUTCHours()] : factor; // hour by hour on days with a storm
      return [potentials[Math.max(0, Math.min(month, potentials.length - 1))], used ? used / 1000 : 1]; });
    const [e103, e60, h10] = [0, 1, 2].map(quantity => integrate(path.map((point, index) => conditions[index][1] * doseRate("cari", axes.cariPotential, quantity, conditions[index][0], cariStormCutoff(quietCutoffs[index], kps[index] ?? 0), point.altitude))));
    const lastMonth = startMonth - 1 + potentials.length - 1, note = "It covers the galactic part." + (isHeld ? ` Its solar data end before this flight, in ${startYear + Math.floor(lastMonth / 12)}-${String(lastMonth % 12 + 1).padStart(2, "0")}, and are held.` : "")
      + (isQuiet ? " It has no record of cosmic ray decreases for this flight and assumes none." : "");
    return [{ name: "CARI-7A (FAA), run with OpenCARI", effectiveDose: e103, ambientDose: h10, note },
      { name: "CARI-7A, older effective dose of ICRP 60", effectiveDose: e60, ambientDose: h10, note: "ICRP 60 gives protons a higher weight. Some services may still report this definition." }];
  }

  /** The published medians of EURADOS Report 2012-03 when the path joins the same airports. */
  function publishedDoses(path) {
    const isNear = (point, [latitude, longitude]) => angleBetween(point, { latitude, longitude }) * models.earthRadius < models.airportMatchDistance;
    const flight = models.publishedFlights.find(candidate => isNear(path[0], candidate.start) && isNear(path.at(-1), candidate.end));
    if (!flight) return [];
    const note = `Published flight ${flight.departure}-${flight.arrival} with its own route, ${flight.duration.toFixed(1)} h long. It is independent of your date. Its effective dose follows the older ICRP 60, so only the ambient dose compares directly.`;
    return [["solar minimum", "SolarMinimum"], ["solar maximum", "SolarMaximum"]].map(([label, key]) => ({ name: `Median of the codes in EURADOS 2012, ${label}`, effectiveDose: flight["effectiveDose" + key], ambientDose: flight["ambientDose" + key], note }));
  }

  /** The warning for a flight whose space weather data have not all arrived, or null (calculator.py, warningText). */
  const warningText = estimates => estimates.length ? `This result is an estimate, because some space weather data for this flight have not arrived yet: ${estimates.join("; ")}. Please try again tomorrow.` : null;

  // ---- The flight (calculator.py)

  return function computeFlight(fields, now = Date.now()) {
    const person = personFactors(fields.sex, Number(fields.height), Number(fields.weight)), mass = Number(fields.mass) || models.defaultMass, notes = [];
    if (mass <= 0 || mass >= 1000) throw new Error("The aircraft mass must be between 0 and 1000 tonnes");
    const { points: path, description } = fields.pathCsv ? flownPath(fields.pathCsv) : assumedPath(fields);
    const middle = new Date(path[Math.floor(path.length / 2)].time), activity = solarActivity(middle.getTime(), now), estimates = [];
    const year = middle.getUTCFullYear() + Math.floor((middle.getTime() - Date.UTC(middle.getUTCFullYear(), 0, 1)) / dayLength) / 365.25;
    const measuredKps = path.map(point => point.time > now ? null : kpAt(point.time)), isCovered = path.at(-1).time >= now - recentDays * dayLength;
    const kps = path.map((point, index) => measuredKps[index] ?? (isCovered ? forecastKpAt(point.time) : null)), isForecast = kps.map((kp, index) => kp !== null && measuredKps[index] === null);
    if (activity.isMissing) estimates.push("solar activity is the mean of the last 27 days");
    const kpRecordEnd = parseDay(weather.kpStart) + weather.kp.length * 3 * hourLength;
    if (path.some((point, index) => isForecast[index] && point.time <= now)) estimates.push("the magnetic field follows the forecast of NOAA, because its index Kp is missing");
    if (path.some((point, index) => kps[index] === null && point.time <= now && point.time > Math.min(kpRecordEnd, now - recentDays * dayLength))) estimates.push("the magnetic field is assumed to be quiet, because its index Kp is missing");
    else if (path.some((point, index) => kps[index] === null && point.time > now && point.time <= now + forecastExpected * dayLength)) estimates.push("the magnetic field is assumed to be quiet, because the forecast of NOAA is missing");
    else if (kps.includes(null)) notes.push("The geomagnetic index Kp is unknown for part of the flight, and a quiet field is assumed there.");
    if (person && person.isOutside) notes.push("The height and weight are outside the range of the simulated bodies, so the size correction is an extrapolation.");
    const quietCutoffs = path.map(point => quietCutoff(point.latitude, point.longitude, year)), cutoffRigidities = quietCutoffs.map((cutoff, index) => stormCutoff(cutoff, kps[index] ?? 0));
    /** Dose from dose rates along the path, with the trapezoidal rule. */
    const integrate = rates => rates.reduce((sum, rate, index) => index ? sum + (rate + rates[index - 1]) / 2 * (path[index].elapsed - path[index - 1].elapsed) / 60 : 0, 0);
    const aircraft = aircraftEffect(mass), ratesAlong = (wIndex, cutoffList, effect) => path.map((point, index) => galacticRates(wIndex, cutoffList[index], point.altitude, effect));
    const galactic = ratesAlong(activity.wIndex, cutoffRigidities, aircraft), outside = ratesAlong(activity.wIndex, cutoffRigidities, null), total = (rates, name) => integrate(rates.map(rate => rate[name]));
    const [solar, solarNote, solarEstimate] = solarRates(path, cutoffRigidities, now);
    if (solarEstimate) estimates.push(solarEstimate);
    if (solarNote) notes.push(solarNote);
    if (solar && Math.max(...solar) > 0) notes.push("The solar particle dose is known to a factor of about 2. The stated uncertainty covers only the galactic part.");
    if (now - Date.parse(weather.updated + "Z") > 2 * dayLength && path[0].time > now) notes.push(`The space weather record of this web site was last updated on ${weather.updated.slice(0, 10)}.`);
    const galacticDose = total(galactic, "effectiveDose"), solarDose = solar && integrate(solar), effectiveDose = galacticDose + (solarDose || 0), names = models.columns.filter(name => name !== "ambientDose");
    const personalDose = person ? effectiveDose * person.sexFactor * (person.size ? person.size.factor : 1) : null;
    if (person && person.size) for (const change of Object.values(person.size.changes)) { change.dose = change.relative * personalDose; change.doseUncertainty = change.relativeUncertainty * personalDose; }
    const known = kps.filter(kp => kp !== null), solarOrZero = solar || path.map(() => 0);
    return { path: description, effectiveDose, galacticDose, uncertainty: models.modelUncertainty * galacticDose, solarDose, ambientDose: total(galactic, "ambientDose"), personalDose, sex: fields.sex || null,
      size: person && person.size, pregnant: Boolean(fields.pregnant), speciesDoses: Object.fromEntries(names.map(name => [name, total(galactic, name)])), solarActivityIndex: activity.wIndex, solarActivitySource: activity.source,
      highestKp: known.length ? Math.max(...known) : null, kpIsForecast: isForecast.includes(true), stormChances: stormChances(path, now), notes, warning: warningText(estimates), solarCycleDoses: Object.fromEntries(Object.entries(models.cycleWIndices).map(([name, wIndex]) => [name, total(ratesAlong(wIndex, quietCutoffs, aircraft), "effectiveDose")])),
      standardCodes: [{ name: "This calculator (PARMA 4), outside the aircraft", effectiveDose: total(outside, "effectiveDose"), ambientDose: total(outside, "ambientDose"), note: "It covers the galactic part, as the codes below do." },
        ...cariDoses(path, integrate, quietCutoffs, measuredKps), ...publishedDoses(path)],
      profile: { speciesRates: Object.fromEntries(names.map(name => [name, galactic.map(rate => rate[name])])), solarRate: solarOrZero, hours: path.map(point => point.elapsed / 60), latitude: path.map(point => point.latitude),
        longitude: path.map(point => point.longitude), altitude: path.map(point => point.altitude), doseRate: galactic.map((rate, index) => rate.effectiveDose + solarOrZero[index]) } };
  };
}
