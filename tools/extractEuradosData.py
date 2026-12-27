"""Extracts the 23 flight profiles (Appendix 2) and the median route doses of the 11 codes (Figures 3.1a and 3.1b) from the PDF of
EURADOS Report 2012-03 into data/. The figures are vector graphics, so the doses are read from the marker coordinates and the grid
lines (0 to 110 µSv). Needs the package pymupdf. Usage: python tools/extractEuradosData.py report.pdf"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pymupdf

dataFolder = Path(__file__).resolve().parents[1] / "data"
document = pymupdf.open(sys.argv[1])


def toDegrees(text, hemisphere):
    """Converts DDMMSS or DDDMMSS text to degrees, negative in the south and west."""
    degrees = int(text[:-4]) + int(text[-4:-2]) / 60 + int(text[-2:]) / 3600
    return -degrees if hemisphere in "SW" else degrees


def readMedians(pageNumber):
    """Median doses (µSv) of the 23 flights in the two panels of a figure page: solar minimum (upper) and maximum (lower)."""
    drawings = document[pageNumber].get_drawings()
    isGrid = lambda drawing: drawing.get("color") and abs(drawing["color"][0] - 0.7529) < 0.01
    horizontalLines = np.array(sorted({round(d["rect"].y0, 2) for d in drawings if isGrid(d) and d["rect"].width > 300}))
    verticalLines = [(d["rect"].x0, d["rect"].y0) for d in drawings if isGrid(d) and d["rect"].height > 150]
    redMarkers = np.array([((d["rect"].x0 + d["rect"].x1) / 2, (d["rect"].y0 + d["rect"].y1) / 2) for d in drawings
                           if d["type"] == "fs" and d.get("fill") and d["fill"][0] > 0.9 and d["fill"][1] < 0.1])
    panelLines = np.split(horizontalLines, [int(np.argmax(np.diff(horizontalLines))) + 1])
    panels = []
    for lines in panelLines:
        spacing = np.median(np.diff(lines))
        inPanel = redMarkers[(redMarkers[:, 1] > lines[0] - 1.5 * spacing) & (redMarkers[:, 1] < lines[-1] + 1.5 * spacing)]
        markers = inPanel[np.argsort(inPanel[:, 0])]
        assert len(markers) == 23, f"{len(markers)} markers"
        columns = np.array(sorted({round(x, 1) for x, y in verticalLines if lines[0] - 30 < y < lines[-1]}))
        # The grid lines at flight numbers 1 to 24 (the frame is not a grey line) check that every marker sits on its flight number.
        assert all(np.min(np.abs(columns - x)) < 1.5 for x, y in markers), "a marker is off its flight number"
        panels.append((lines, markers))
    return panels


def axisValues(lines, markerHeights, zeroLine):
    """Doses at the heights of the markers; the grid lines are 10 µSv apart and zeroLine is the height of 0 µSv."""
    spacing = np.polyfit(np.arange(len(lines)), lines, 1)[0]
    return 10.0 * (zeroLine - markerHeights) / spacing


text = "\n".join(page.get_text("text") for page in document)
flightRows = re.findall(r"(\d{3});([A-Z]{4});([A-Z]{4});\d\d/\d\d/\d{4};\d\d:\d\d", text)
flights = {int(number): (departure, arrival) for number, departure, arrival in flightRows}
waypointRows = re.findall(r"(?<!\d)(\d{3});(AER|TOC|INT|TOD);(\d{3});(\d\d):(\d\d);(\d{6})([NS]);(\d{7})([EW])", text)
waypoints = pd.DataFrame([(int(number), *flights[int(number)], kind, int(level), 60 * int(hours) + int(minutes),
                           round(toDegrees(latitude, northSouth), 5), round(toDegrees(longitude, eastWest), 5))
                          for number, kind, level, hours, minutes, latitude, northSouth, longitude, eastWest in waypointRows],
                         columns=["flight", "departure", "arrival", "kind", "flightLevel", "elapsedTime", "latitude", "longitude"])
assert sorted(waypoints["flight"].unique()) == list(range(1, 24))
assert (waypoints.groupby("flight")["elapsedTime"].apply(lambda times: (times.diff().dropna() > 0).all())).all()
waypoints.to_csv(dataFolder / "euradosFlights.csv", index=False)

medians = {"flight": range(1, 24)}
for quantity, pageNumber in (("ambientDose", 34), ("effectiveDose", 35)):
    for period, (lines, markers) in zip(("SolarMinimum", "SolarMaximum"), readMedians(pageNumber)):
        # Grid lines run from 110 (top; the frame may hide it) down to 0 or 10 µSv: the axis labels give the height of zero.
        words = [word for word in document[pageNumber].get_text("words") if word[4] == "0" and word[0] < markers[0, 0]]
        zeroCandidates = [(word[1] + word[3]) / 2 for word in words]
        spacing = np.polyfit(np.arange(len(lines)), lines, 1)[0]
        zeroLabel = min(zeroCandidates, key=lambda height: abs(height - lines[-1]))
        zeroLine = lines[-1] + spacing * round((zeroLabel - lines[-1]) / spacing)
        print(quantity, period, "lines", len(lines), "last line", lines[-1], "zero label", round(zeroLabel, 1), "zero", round(zeroLine, 1))
        medians[quantity + period] = np.round(axisValues(lines, markers[:, 1], zeroLine), 2)
medianTable = pd.DataFrame(medians)
medianTable.to_csv(dataFolder / "euradosMedians.csv", index=False)
print(medianTable.to_string(index=False))
