"""Airport coordinates from the OurAirports table (public domain, https://ourairports.com/data/)."""
from dataclasses import dataclass
from functools import lru_cache

import pandas as pd

from .paths import airportFile


@dataclass(frozen=True)
class Airport:
    """One airport: its codes, name, latitude and longitude (degrees, north and east positive) and elevation (feet)."""
    icaoCode: str
    iataCode: str
    name: str
    latitude: float
    longitude: float
    elevation: float


@lru_cache(maxsize=1)
def airportTable():
    """Returns the OurAirports table (pandas DataFrame) without closed airports and heliports."""
    table = pd.read_csv(airportFile, keep_default_na=False, usecols=["ident", "type", "name", "latitude_deg", "longitude_deg",
                                                                     "elevation_ft", "icao_code", "iata_code"])
    placeholderCode = "XXX"  # code for an unknown airport; the table gives it to a fictitious airport at the North Pole
    return table[~table["type"].isin(["closed", "heliport", "balloonport"]) & (table["iata_code"] != placeholderCode)]


def findAirport(code):
    """Finds an airport by its International Civil Aviation Organization (ICAO, 4 letters) or International Air Transport
    Association (IATA, 3 letters) code. Raises ValueError if there is none."""
    code = code.strip().upper()
    table = airportTable()
    if len(code) == 3:
        matches = table[table["iata_code"] == code]
    else:
        matches = table[(table["icao_code"] == code) | (table["ident"] == code)]
    if code == "" or matches.empty:
        raise ValueError(f"No airport with the code '{code}'")
    row = matches.iloc[0]
    return Airport(row["icao_code"] or row["ident"], row["iata_code"], row["name"], float(row["latitude_deg"]),
                   float(row["longitude_deg"]), float(row["elevation_ft"] or 0.0))
