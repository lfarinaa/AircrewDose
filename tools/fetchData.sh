#!/bin/bash
# Downloads the third-party codes and data the calculator needs into thirdParty/ (not tracked), checks them against known
# checksums, and builds the PARMA driver. Add --with-cari to fetch also the FAA CARI-7A package used in the validation,
# or --with-bodies to fetch the ICRP reference bodies used in bodySize/.
set -euo pipefail
repositoryFolder="$(cd "$(dirname "$0")/.." && pwd)"
thirdPartyFolder="$repositoryFolder/thirdParty"
mkdir -p "$thirdPartyFolder/downloads"
cd "$thirdPartyFolder"

fetchChecked() { # address, file name, expected sha256
    [ -f "downloads/$2" ] || curl -sSfL -A "Mozilla/5.0" -o "downloads/$2" "$1"
    echo "$3  downloads/$2" | sha256sum --check --quiet || { echo "Checksum of $2 changed: a new version was published. Check it before updating this script."; exit 1; }
}

# PARMA 4.19 (Sato 2015, 2016): free for non-commercial use, copyright Japan Atomic Energy Agency
fetchChecked https://phits.jaea.go.jp/expacs/data/parma_cpp.zip parma_cpp_4.19.zip b1f9c68a41cb120070c232d875c9d55fde85a32aa928053e08bf0ecf716456a8
mkdir -p parma && unzip -qo downloads/parma_cpp_4.19.zip -d parma

# MAIRE+ dose responses to primary protons (University of Surrey, CC BY-NC-SA 4.0)
fetchChecked https://files.pythonhosted.org/packages/py3/a/atmosphericRadiationDoseAndFlux/atmosphericradiationdoseandflux-1.0.17-py3-none-any.whl maire_responses_1.0.17.whl f4a6ab8d06fe3e269da599f5a0ec2ef59d3e5238d987b82e9e36d4e8b618e6a0
mkdir -p maire && unzip -qo downloads/maire_responses_1.0.17.whl -d maire

# OpenCARI (Apache 2.0): geomagnetic cutoff grids for 2015 to 2030, and the CARI-7A engine used in the validation
openCariCommit=92165abc76154e00372ba99045952bc8bfaf85de
if [ ! -d opencari ]; then git clone -q https://github.com/masterpilots/opencari opencari; fi
git -C opencari checkout -q "$openCariCommit"

# Airport coordinates (OurAirports, public domain; updated daily, so no checksum)
[ -f airports.csv ] || curl -sSfL -o airports.csv https://davidmegginson.github.io/ourairports-data/airports.csv

if [ "${1:-}" = "--with-cari" ]; then
    fetchChecked https://www.faa.gov/sites/faa.gov/files/data_research/research/med_humanfacs/aeromedical/cari_7Aexe.zip cari_7Aexe.zip 97a2a32ca770a46bb7df60a072ca2a8cc019916ca602e37629820e09af5d1f87
    mkdir -p cari7a && unzip -qo downloads/cari_7Aexe.zip -d cari7a
fi

if [ "${1:-}" = "--with-bodies" ]; then # ICRP Publication 110 reference bodies, for the study in bodySize/
    fetchChecked https://cern.ch/geant4-data/datasets/examples/advanced/ICRP110Phantoms/ICRPdata.tar.gz ICRPdata.tar.gz 672b3569c35df1bcad15bebf6e85b337e9122af76d82c1e5876870d4d85e38e3
    mkdir -p icrp110 && tar xzf downloads/ICRPdata.tar.gz -C icrp110
    g++ -O2 -o parma/parmaSpectra "$repositoryFolder/bodySize/parmaSpectra.cpp" parma/subroutines.cpp
fi

g++ -O2 -o parma/parmaDoseRates "$repositoryFolder/native/parmaDoseRates.cpp" parma/subroutines.cpp
echo "Third-party codes and data are ready in $thirdPartyFolder"
