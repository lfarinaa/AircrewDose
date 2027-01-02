"""Text and dictionary forms of a result."""
import numpy as np

from .pilot import sizeExponents

# Limits and reference levels (mSv): Council Directive 2013/59/Euratom, articles 9 (occupational limit, per year), 10 (unborn child,
# for the rest of the pregnancy after it is declared) and 35 (aircrew: assessment above 1 mSv, stricter requirements above 6 mSv per year).
annualLimit, unbornChildLimit, assessmentLevel, strictLevel = 20.0, 1.0, 1.0, 6.0


weightChange = 5.0  # kg, the change in body weight whose effect is reported


def sizeDictionary(dose):
    """Effect of the pilot's size: size factor with uncertainty, and the dose change (µSv, with uncertainty) for weightChange more fat or
    muscle. None without height and weight."""
    pilot = dose.pilot
    if pilot.sizeFactor is None:
        return None
    changes = {tissue: pilot.weightChangeEffect(tissue, weightChange) for tissue in ("fat", "muscle") if tissue in sizeExponents()}
    return {"height": pilot.height, "weight": pilot.weight, "factor": pilot.sizeFactor[0], "factorUncertainty": pilot.sizeFactor[1], "weightChange": weightChange, "particleEffects": pilot.particleChanges(weightChange),
            "changes": {tissue: {"relative": change, "relativeUncertainty": uncertainty, "dose": change * dose.personalDose,
                                 "doseUncertainty": uncertainty * dose.personalDose} for tissue, (change, uncertainty) in changes.items()}}


def resultDictionary(dose):
    """The main numbers of a FlightDose as a dictionary that can be written as JSON (doses in µSv)."""
    return {"path": dose.pathDescription, "effectiveDose": dose.effectiveDose, "galacticDose": dose.galacticDose,
            "uncertainty": dose.uncertainty, "solarDose": dose.solarDose, "ambientDose": dose.ambientDose,
            "personalDose": dose.personalDose, "sex": dose.pilot.sex, "size": sizeDictionary(dose), "pregnant": dose.pilot.pregnant,
            "speciesDoses": dose.speciesDoses, "solarActivityIndex": dose.solarActivity.wIndex, "solarActivitySource": dose.solarActivity.source,
            "highestKp": None if dose.profile["kpIndex"].isna().all() else float(np.nanmax(dose.profile["kpIndex"])), "kpIsForecast": dose.kpIsForecast, "stormChances": dose.stormChances, "notes": dose.notes, "warning": dose.warning, "solarCycleDoses": dose.solarCycleDoses, "standardCodes": dose.standardCodes,
            "profile": {"speciesRates": {name: dose.profile[f"{name}DoseRate"].round(4).tolist() for name in dose.speciesDoses},
                        "solarRate": dose.profile["solarDoseRate"].fillna(0).round(4).tolist(), "hours": (dose.profile["elapsedTime"] / 60).round(3).tolist(), "latitude": dose.profile["latitude"].round(3).tolist(),
                        "longitude": dose.profile["longitude"].round(3).tolist(), "altitude": dose.profile["altitude"].round(0).tolist(),
                        "doseRate": (dose.profile["galacticDoseRate"] + dose.profile["solarDoseRate"].fillna(0)).round(4).tolist()}}


def resultText(dose):
    """A FlightDose as text for the terminal."""
    solarText = "not assessed" if dose.solarDose is None else f"{dose.solarDose:.2f} µSv"
    lines = [*([f"WARNING: {dose.warning}", ""] if dose.warning else []), dose.pathDescription, "",
             f"Effective dose                {dose.effectiveDose:6.1f} µSv  (standard uncertainty of the galactic part about {dose.uncertainty:.1f} µSv)",
             f"  from galactic cosmic rays   {dose.galacticDose:6.1f} µSv",
             f"  from solar particles        {solarText}",
             f"Ambient dose equivalent H*(10) {dose.ambientDose:5.1f} µSv  (galactic; comparable with an onboard dosimeter)"]
    if dose.personalDose is not None:
        lines.append(f"Estimate for this {dose.pilot.sex} body  {dose.personalDose:6.1f} µSv  (not the regulatory quantity)")
    size = sizeDictionary(dose)
    if size:
        lines.append(f"  effect of the body size     {100 * (size['factor'] - 1):+6.1f} % ± {100 * size['factorUncertainty']:.1f}")
        lines += [f"  with {size['weightChange']:.0f} kg more {tissue:12s}{change['dose']:+7.2f} µSv ({100 * change['relative']:+.1f} % ± {100 * change['relativeUncertainty']:.1f})"
                  for tissue, change in size["changes"].items()]
    if dose.pilot.pregnant:
        lines.append(f"Share of the {unbornChildLimit:.0f} mSv limit for the unborn child: {dose.effectiveDose / (10 * unbornChildLimit):.1f} %")
    lines.append(f"Same flight over the solar cycle: {dose.solarCycleDoses['solarMinimum']:.1f} µSv at solar minimum, "
                 f"{dose.solarCycleDoses['average']:.1f} on average, {dose.solarCycleDoses['solarMaximum']:.1f} at solar maximum (galactic, quiet field)")
    lines += [f"{code['name']}: effective dose {code['effectiveDose']:.1f} µSv, H*(10) {code['ambientDose']:.1f} µSv. {code['note']}" for code in dose.standardCodes]
    lines += [f"Solar activity index          {dose.solarActivity.wIndex:6.0f} MV   ({dose.solarActivity.source})"]
    if dose.kpIsForecast:
        lines.append(f"Highest geomagnetic index Kp  {np.nanmax(dose.profile['kpIndex']):6.1f}      (forecast by NOAA)")
    if dose.stormChances:
        lines.append("Chance of a solar radiation storm (S1 or stronger), forecast by NOAA: " + ", ".join(f"{chance:.0f} % on {day}" for day, chance in dose.stormChances.items()))
    lines += [f"Note: {note}" for note in dose.notes]
    return "\n".join(lines)
