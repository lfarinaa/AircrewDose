// Writes the particle spectrum of PARMA at one condition: one line per energy bin with the bin edges' centre and width (MeV) and, for
// neutrons, protons, positive and negative muons, electrons, positrons and photons, the flux in the bin (per cm^2 and s) and the ICRP 116
// coefficient (pSv cm^2). Arguments: W-index (MV), cutoff rigidity (GV), altitude (km), geometry. Runs in the PARMA folder.
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

double getdcpp(double altitude, double latitude);
double getSpecCpp(int particle, double wIndex, double cutoffRigidity, double depth, double energy, double geometry);
double get511fluxCpp(double wIndex, double cutoffRigidity, double depth);

int main(int argumentCount, char **arguments) {
    if (argumentCount != 5) return 1;
    const double wIndex = atof(arguments[1]), cutoffRigidity = atof(arguments[2]), geometry = atof(arguments[4]);
    const double depth = getdcpp(atof(arguments[3]), 100.0); // 100 selects the US Standard Atmosphere 1976
    const int particles[7] = {0, 1, 29, 30, 31, 32, 33};
    std::ifstream table("dcc/ICRP116.inp");
    std::string line;
    std::getline(table, line);
    std::getline(table, line);
    for (int bin = 1; bin <= 140; bin++) {
        std::getline(table, line);
        std::istringstream fields(line);
        double energy, width, coefficients[34];
        fields >> energy >> width;
        for (double &coefficient : coefficients) fields >> coefficient;
        std::cout << energy << " " << width;
        for (int particle : particles) {
            double flux = getSpecCpp(particle, wIndex, cutoffRigidity, depth, energy, geometry) * width;
            if (particle == 33 && bin == 78) flux += get511fluxCpp(wIndex, cutoffRigidity, depth); // bin of the 511 keV line
            std::cout << " " << flux << " " << coefficients[particle];
        }
        std::cout << "\n";
    }
}
