"""Tests of the flight path, geomagnetic, galactic and solar particle models. None needs the network."""
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import pytest

from aircrewdose import Pilot, assumedFlightPath, computeFlightDose, readFlightPath
from aircrewdose import geomagnetism, solarParticleDose, spaceWeather
from aircrewdose.airports import findAirport
from aircrewdose.flightPath import greatCircleDistance, interpolateGreatCircle
from aircrewdose.galacticDose import cockpitGeometry, galacticDoseRates
from aircrewdose.paths import parmaFolder

departureTime = datetime(2024, 3, 1, 10, tzinfo=timezone.utc)


def testParmaMatchesItsOwnSampleOutput():
    """The driver reproduces the effective doses shipped with PARMA (DoseOut/ERII-exp.ICRP116, conditions in W, Rc, depth and g)."""
    sample = np.loadtxt(parmaFolder / "DoseOut" / "ERII-exp.ICRP116", skiprows=3)
    atmosphere = np.loadtxt(parmaFolder / "input" / "AtomDepth.inp", skiprows=1, max_rows=75)
    altitudes = np.interp(np.log(sample[:, 2]), np.log(atmosphere[::-1, 1]), atmosphere[::-1, 0]) if atmosphere[0, 1] > atmosphere[-1, 1] \
        else np.interp(np.log(sample[:, 2]), np.log(atmosphere[:, 1]), atmosphere[:, 0])
    rates = galacticDoseRates(sample[:, 0], sample[:, 1], altitudes / 0.3048e-3, sample[:, 3])
    assert np.allclose(rates["effectiveDose"], sample[:, 38], rtol=0.01)


def testDoseRatePhysics():
    """The dose rate grows with altitude and falls with shielding and solar activity; an aircraft lowers only the neutron part."""
    rate = lambda *condition: galacticDoseRates(*condition).iloc[0]
    reference = rate(70.0, 2.0, 35000.0)
    assert rate(70.0, 2.0, 39000.0)["effectiveDose"] > reference["effectiveDose"]
    assert rate(70.0, 12.0, 35000.0)["effectiveDose"] < reference["effectiveDose"]
    assert rate(150.0, 2.0, 35000.0)["effectiveDose"] < reference["effectiveDose"]
    cockpit = rate(70.0, 2.0, 35000.0, cockpitGeometry(245.0))
    assert cockpit["neutrons"] < reference["neutrons"] and cockpit["protons"] == reference["protons"]


def testGreatCircle():
    """A quarter of the equator is a quarter of the circumference, its middle is at 45 degrees, and the date line is crossed the short way."""
    assert greatCircleDistance(0, 0, 0, 90) == pytest.approx(np.pi / 2 * 6371.0)
    latitude, longitude = interpolateGreatCircle(0, 0, 0, 90, np.array([0.5]))
    assert (latitude[0], longitude[0]) == (pytest.approx(0, abs=1e-9), pytest.approx(45))
    assert abs(interpolateGreatCircle(10, 170, 10, -170, np.array([0.5]))[1][0]) == pytest.approx(180)


@pytest.mark.parametrize("departure, arrival", [("MAD", "JFK"), ("LEMD", "LEBL"), ("AKL", "SCL")])
def testAssumedPath(departure, arrival):
    """Assumed paths start and end at the airports, last as long as asked, and have increasing times and sensible altitudes."""
    path = assumedFlightPath(departure, arrival, departureTime, duration=6.0)
    assert path.duration == pytest.approx(6.0) and np.all(np.diff(path.elapsedTime) > 0)
    assert path.altitude[0] < 6000 and path.altitude[-1] < 6000 and 30000 <= path.altitude.max() <= 41000


@pytest.mark.parametrize("code", ["XXX", "", "QQQQ"])
def testUnknownAirportIsRefused(code):
    """Codes that belong to no real airport raise an error."""
    with pytest.raises(ValueError, match="No airport"):
        findAirport(code)


def testShortFlightStaysLow():
    """A flight shorter than a full climb and descent does not reach the cruise level."""
    assert assumedFlightPath("LEMD", "LEBL", departureTime, duration=0.5).altitude.max() < 25000


def testReadPath(tmp_path):
    """A path file is read back; flight levels in place of feet and decreasing times are refused."""
    pathFile = tmp_path / "path.csv"
    pathFile.write_text("time,latitude,longitude,altitude\n2024-03-01T10:00,40,-3,0\n2024-03-01T11:00,45,-10,35000\n2024-03-01T12:00,50,-20,37000\n")
    assert readFlightPath(pathFile).duration == pytest.approx(2.0)
    pathFile.write_text("time,latitude,longitude,altitude\n2024-03-01T10:00,40,-3,0\n2024-03-01T11:00,45,-10,350\n")
    with pytest.raises(ValueError, match="feet"):
        readFlightPath(pathFile)
    pathFile.write_text("time,latitude,longitude,altitude\n2024-03-01T10:00,40,-3,0\n2024-03-01T09:00,45,-10,35000\n")
    with pytest.raises(ValueError, match="increase"):
        readFlightPath(pathFile)


def testCutoffRigidity():
    """Shielding is strong near the magnetic equator and absent at the poles, and a storm never raises it."""
    assert geomagnetism.quietCutoffRigidity(10.0, 100.0, 2026.5) > 15.0
    assert geomagnetism.quietCutoffRigidity(85.0, 0.0, 2026.5) < 0.2
    cutoffs = np.linspace(0, 17, 50)
    assert np.all(geomagnetism.stormCutoffRigidity(cutoffs, 7.0) <= cutoffs)
    assert np.array_equal(geomagnetism.stormCutoffRigidity(cutoffs, 3.0), cutoffs)
    olderGrid, newerGrid = geomagnetism.cutoffGrid(2014.9), geomagnetism.cutoffGrid(2015.0)
    assert np.median(np.abs(olderGrid - newerGrid)) < 0.5


def testWIndexInvertsTheMonitorModel():
    """The index derived from a predicted monitor count rate is the index the prediction was made for."""
    wIndexValues, countRates = spaceWeather.monitorResponseCurve()
    assert np.all(np.diff(countRates) < 0)
    assert spaceWeather.wIndexFromCounts(countRates[20:60] * spaceWeather.ouluNormalisation) == pytest.approx(wIndexValues[20:60])


def testSolarResponseAgainstAnimaire():
    """The solar dose reproduces the table in the AniMAIRE README (thirdParty source: github.com/ssc-maire/AniMAIRE-public): protons
    2.56 R^-3.41 per (cm² s sr GV) at 65 N, 25 E in December 2006. AniMAIRE traces directions; here the vertical cutoff is used."""
    spectrum = solarParticleDose.SolarProtonSpectrum(2.56, 3.41)
    cutoff = float(geomagnetism.quietCutoffRigidity(65.0, 25.0, 2015.0))
    publishedRates = {9.4488: 3.108676, 11.2776: 5.993970, 12.1920: 7.953998}  # km, µSv/h
    for altitudeKilometres, publishedRate in publishedRates.items():
        assert solarParticleDose.solarDoseRate(spectrum, cutoff, altitudeKilometres / 0.3048e-3) == pytest.approx(publishedRate, rel=0.05)


def testSpectrumFitRecoversASpectrum():
    """The fit returns the spectrum whose satellite fluxes it is given."""
    amplitude, spectralIndex = 3.0, 5.0
    differentialFlux = lambda energy: amplitude * solarParticleDose.rigidityOf(energy) ** -spectralIndex / solarParticleDose.fluxPerRigidity(1.0, energy)
    integralFlux = amplitude / (spectralIndex - 1) * solarParticleDose.rigidityOf(500.0) ** (1 - spectralIndex)
    fluxes = differentialFlux(solarParticleDose.channel201Energy), differentialFlux(solarParticleDose.channel334Energy)
    for integral in (integralFlux, 0.0):
        fitted = solarParticleDose.fitSpectrum(*fluxes, integral)
        assert (fitted.amplitude, fitted.spectralIndex) == (pytest.approx(amplitude, rel=1e-3), pytest.approx(spectralIndex, rel=1e-3))


def testEventDetection():
    """Noise gives no event; hours with a strong excess do."""
    generator = np.random.default_rng(1)
    hours = pd.date_range("2026-12-20", periods=168, freq="1h", tz="UTC")
    table = pd.DataFrame({"flux201": generator.normal(4e-4, 4e-5, 168), "flux334": generator.normal(1e-4, 1e-5, 168),
                          "integral500": generator.normal(0.2, 0.005, 168)}, index=hours)
    assert len(solarParticleDose.hourlySpectra(table)) == 0
    table.iloc[100:104] += [0.1, 0.02, 0.5]
    assert list(solarParticleDose.hourlySpectra(table)) == list(hours[100:104])


def testFlightDoseAndPilot():
    """The species add up to the total, and the sex factor only changes the separate estimate."""
    path = assumedFlightPath("MAD", "JFK", departureTime)
    dose = computeFlightDose(path, Pilot("female"), wIndex=80.0, kpIndex=1.0, useLiveProtons=False)
    assert sum(dose.speciesDoses.values()) == pytest.approx(dose.galacticDose)
    assert 10 < dose.effectiveDose < 60 and dose.sexSpecificDose == pytest.approx(dose.effectiveDose * 5.72 / 5.46)
    assert dose.solarDose is None
    with pytest.raises(ValueError):
        Pilot("unknown")
