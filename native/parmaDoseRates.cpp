// Dose rates of the PARMA 4 model for a list of conditions, read from the standard input and written to the standard output.
// It evaluates the same sum as main.cpp of the PARMA package, for three quantities at once, and must run in the PARMA folder
// (PARMA reads its tables from there).
//
// Each input line holds the W-index (solar activity, MV), the vertical cutoff rigidity (GV), the pressure altitude (km), and the
// local geometry parameter g (10 for free air; between -10 and 0 for a cockpit, minus the aircraft mass in units of 100 t).
// Each output line holds the effective dose rates (ICRP 116, isotropic, microsievert per hour) of neutrons, protons, heavier ions,
// muons, electrons plus positrons, and photons, then the ambient dose equivalent rate H*(10) (microsievert per hour) and the
// count rate of a 6-tube NM64 neutron monitor (hundreds of counts per hour).
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

double getdcpp(double altitude, double latitude);
double getSpecCpp(int particle, double wIndex, double cutoffRigidity, double depth, double energy, double geometry);
double get511fluxCpp(double wIndex, double cutoffRigidity, double depth);

const int lastParticle = 33;      // PARMA particle numbers: 0 neutron, 1 to 28 H to Ni, 29 and 30 muons, 31 electron, 32 positron, 33 photon
const int energyBinCount = 140;   // number of energy bins of the PARMA conversion tables
const int annihilationBin = 78;   // energy bin of the 511 keV line (main.cpp of PARMA)
const double usStandardAtmosphere = 100.0; // latitude code that selects the US Standard Atmosphere 1976, the definition of pressure altitude

struct ConversionTable {
    std::vector<double> energy, width;
    std::vector<std::vector<double>> coefficient; // [energy bin][particle], pSv cm^2
};

// Reads one fluence-to-dose conversion table of the PARMA package.
ConversionTable readConversionTable(const std::string &fileName) {
    std::ifstream tableFile(fileName);
    if (!tableFile) { std::cerr << "Cannot open " << fileName << "\n"; exit(1); }
    std::string line;
    std::getline(tableFile, line);
    std::getline(tableFile, line);
    ConversionTable table;
    for (int bin = 0; bin < energyBinCount; bin++) {
        std::getline(tableFile, line);
        std::istringstream fields(line);
        double energy, width;
        fields >> energy >> width;
        std::vector<double> coefficients(lastParticle + 1);
        for (double &coefficient : coefficients) fields >> coefficient;
        table.energy.push_back(energy);
        table.width.push_back(width);
        table.coefficient.push_back(coefficients);
    }
    return table;
}

// Index of the output column of a particle: neutrons, protons, heavier ions, muons, electrons plus positrons, photons.
int speciesColumn(int particle) {
    if (particle <= 1) return particle;
    if (particle <= 28) return 2;
    if (particle <= 30) return 3;
    if (particle <= 32) return 4;
    return 5;
}

int main() {
    const ConversionTable effective = readConversionTable("dcc/ICRP116.inp");
    const ConversionTable ambient = readConversionTable("dcc/h10ICRP.inp");
    const ConversionTable monitor = readConversionTable("dcc/NM06tub.inp");
    const double doseUnit = 3600.0e-6;        // pSv/s to microsievert per hour
    const double countUnit = 3600.0 / 100.0;  // counts per second to hundreds of counts per hour
    double wIndex, cutoffRigidity, altitude, geometry;
    while (std::cin >> wIndex >> cutoffRigidity >> altitude >> geometry) {
        const double depth = getdcpp(altitude, usStandardAtmosphere);
        double effectiveRate[6] = {}, ambientRate = 0.0, countRate = 0.0;
        for (int particle = 0; particle <= lastParticle; particle++) {
            for (int bin = 0; bin < energyBinCount; bin++) {
                double flux = getSpecCpp(particle, wIndex, cutoffRigidity, depth, effective.energy[bin], geometry);
                if (particle == lastParticle && bin + 1 == annihilationBin) flux += get511fluxCpp(wIndex, cutoffRigidity, depth) / effective.width[bin];
                const double binFlux = flux * effective.width[bin];
                effectiveRate[speciesColumn(particle)] += binFlux * effective.coefficient[bin][particle];
                ambientRate += binFlux * ambient.coefficient[bin][particle];
                countRate += binFlux * monitor.coefficient[bin][particle];
            }
        }
        for (double rate : effectiveRate) std::cout << rate * doseUnit << " ";
        std::cout << ambientRate * doseUnit << " " << countRate * countUnit << "\n";
    }
    return 0;
}
