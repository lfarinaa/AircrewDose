"""Folders of the third-party codes and data (filled by tools/fetchData.sh) and of the cached downloads."""
from pathlib import Path

repositoryFolder = Path(__file__).resolve().parents[2]
thirdPartyFolder = repositoryFolder / "thirdParty"
parmaFolder = thirdPartyFolder / "parma"
cutoffGridFolder = thirdPartyFolder / "opencari" / "data" / "derived" / "cutoff_grids"
solarProtonResponseFile = thirdPartyFolder / "maire" / "atmosphericRadiationDoseAndFlux" / "data" / "proton" / "edose.rpf"
airportFile = thirdPartyFolder / "airports.csv"
cacheFolder = repositoryFolder / "cache"
