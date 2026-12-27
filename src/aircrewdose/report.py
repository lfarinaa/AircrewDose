"""Text and dictionary forms of a result."""
import numpy as np

# Limits and reference levels (mSv): Council Directive 2013/59/Euratom, articles 9 (occupational limit, per year), 10 (unborn child,
# for the rest of the pregnancy after it is declared) and 35 (aircrew: assessment above 1 mSv, stricter requirements above 6 mSv per year).
annualLimit, unbornChildLimit, assessmentLevel, strictLevel = 20.0, 1.0, 1.0, 6.0


def resultDictionary(dose):
    """The main numbers of a FlightDose as a dictionary that can be written as JSON (doses in µSv)."""
    return {"path": dose.pathDescription, "effectiveDose": dose.effectiveDose, "galacticDose": dose.galacticDose,
            "uncertainty": dose.uncertainty, "solarDose": dose.solarDose, "ambientDose": dose.ambientDose,
            "sexSpecificDose": dose.sexSpecificDose, "sex": dose.pilot.sex, "pregnant": dose.pilot.pregnant,
            "speciesDoses": dose.speciesDoses, "solarActivityIndex": dose.solarActivity.wIndex, "solarActivitySource": dose.solarActivity.source,
            "highestKp": None if dose.profile["kpIndex"].isna().all() else float(np.nanmax(dose.profile["kpIndex"])), "notes": dose.notes,
            "profile": {"hours": (dose.profile["elapsedTime"] / 60).round(3).tolist(), "latitude": dose.profile["latitude"].round(3).tolist(),
                        "longitude": dose.profile["longitude"].round(3).tolist(), "altitude": dose.profile["altitude"].round(0).tolist(),
                        "doseRate": (dose.profile["galacticDoseRate"] + dose.profile["solarDoseRate"].fillna(0)).round(4).tolist()}}


def resultText(dose):
    """A FlightDose as text for the terminal."""
    solarText = "not assessed" if dose.solarDose is None else f"{dose.solarDose:.2f} µSv"
    lines = [dose.pathDescription, "",
             f"Effective dose                {dose.effectiveDose:6.1f} µSv  (standard uncertainty about {dose.uncertainty:.1f} µSv)",
             f"  from galactic cosmic rays   {dose.galacticDose:6.1f} µSv",
             f"  from solar particles        {solarText}",
             f"Ambient dose equivalent H*(10) {dose.ambientDose:5.1f} µSv  (galactic; comparable with an onboard dosimeter)"]
    if dose.sexSpecificDose is not None:
        lines.append(f"Estimate for a {dose.pilot.sex} body     {dose.sexSpecificDose:6.1f} µSv  (not the regulatory quantity)")
    if dose.pilot.pregnant:
        lines.append(f"Share of the {unbornChildLimit:.0f} mSv limit for the unborn child: {dose.effectiveDose / (10 * unbornChildLimit):.1f} %")
    lines += [f"Solar activity index          {dose.solarActivity.wIndex:6.0f} MV   ({dose.solarActivity.source})"]
    lines += [f"Note: {note}" for note in dose.notes]
    return "\n".join(lines)
