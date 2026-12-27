// Organ doses of a voxel body in an isotropic field of cosmic-ray secondaries (Geant4 11).
//
// Usage: bodyDose bodyFile spectrumFile eventCount outputFile seed
//   bodyFile: written by buildBody.py; spectrumFile: written by parmaSpectra, or one with a single filled bin.
//
// Every organ has its own material, so that the navigation may skip the borders between voxels of one organ and a step always belongs to
// the organ of its material. Particle type and energy bin are drawn in proportion to flux times ICRP 116 coefficient (importance sampling),
// and the event weight restores the flux. A direction is drawn isotropically and a starting point uniformly on the faces of the voxel box seen
// from it; the weight contains the projected area of the box, which makes the field isotropic with unit weight per unit fluence.
//
// Output: for each organ, particle and batch, the sum of weight * wR * deposited energy (MeV cm^2 times flux), where wR is the ICRP 103
// radiation weighting factor of the particle that enters the body. Events are split into batches to estimate the statistical uncertainty.
#include <G4Box.hh>
#include <G4Element.hh>
#include <G4Event.hh>
#include <G4LogicalVolume.hh>
#include <G4Material.hh>
#include <G4NistManager.hh>
#include <G4PVParameterised.hh>
#include <G4PVPlacement.hh>
#include <G4ParticleGun.hh>
#include <G4ParticleTable.hh>
#include <G4PhantomParameterisation.hh>
#include <G4PhysicalConstants.hh>
#include <G4Run.hh>
#include <G4RunManagerFactory.hh>
#include <G4Step.hh>
#include <G4SystemOfUnits.hh>
#include <G4UserRunAction.hh>
#include <G4UserSteppingAction.hh>
#include <G4VUserActionInitialization.hh>
#include <G4VUserDetectorConstruction.hh>
#include <G4VUserPrimaryGeneratorAction.hh>
#include <QGSP_BERT_HP.hh>
#include <Randomize.hh>
#include <array>
#include <cmath>
#include <fstream>
#include <sstream>
#include <vector>

const int batchCount = 20, speciesCount = 7, organCount = 256;
const char *const speciesNames[speciesCount] = {"neutron", "proton", "mu+", "mu-", "e-", "e+", "gamma"};
using ScoreTable = std::vector<double>; // [batch][species][organ]
int scoreIndex(int batch, int species, int organ) { return (batch * speciesCount + species) * organCount + organ; }
std::vector<int> organOfMaterial;       // organ number of each Geant4 material index
G4ThreeVector boxHalfSize;
ScoreTable totalScore(batchCount * speciesCount * organCount, 0.0);

// Radiation weighting factor of ICRP Publication 103 (2007), eq. 4.3 for neutrons; energy in MeV.
double radiationWeight(int species, double energy) {
    if (species == 1) return 2.0;
    if (species != 0) return 1.0;
    if (energy < 1.0) return 2.5 + 18.2 * std::exp(-std::pow(std::log(energy), 2) / 6.0);
    if (energy <= 50.0) return 5.0 + 17.0 * std::exp(-std::pow(std::log(2.0 * energy), 2) / 6.0);
    return 2.5 + 3.25 * std::exp(-std::pow(std::log(0.04 * energy), 2) / 6.0);
}

struct SourceBin { int species; double energy, width, weight; };
struct Source { std::vector<SourceBin> bins; std::vector<double> cumulative; };

// Reads the spectrum and prepares the importance sampling of its bins.
Source readSource(const std::string &fileName) {
    std::ifstream file(fileName);
    Source source;
    std::vector<double> importance;
    double total = 0.0;
    std::string line;
    while (std::getline(file, line)) {
        std::istringstream fields(line);
        double energy, width, flux, coefficient;
        fields >> energy >> width;
        for (int species = 0; species < speciesCount; species++) {
            fields >> flux >> coefficient;
            if (flux <= 0.0 || coefficient <= 0.0) continue;
            source.bins.push_back({species, energy, width, flux});
            importance.push_back(flux * coefficient);
            total += flux * coefficient;
        }
    }
    double sum = 0.0;
    for (size_t bin = 0; bin < importance.size(); bin++) {
        const double probability = importance[bin] / total;
        source.bins[bin].weight /= probability;
        source.cumulative.push_back(sum += probability);
    }
    return source;
}

class BodyConstruction : public G4VUserDetectorConstruction {
  public:
    explicit BodyConstruction(const std::string &fileName) : bodyFile(fileName) {}
    G4VPhysicalVolume *Construct() override {
        std::ifstream header(bodyFile);
        size_t countX, countY, countZ, organsPresent;
        double sizeX, sizeY, sizeZ;
        header >> countX >> countY >> countZ >> sizeX >> sizeY >> sizeZ >> organsPresent;
        const char *symbols[13] = {"H", "C", "N", "O", "Na", "Mg", "P", "S", "Cl", "K", "Ca", "Fe", "I"};
        auto *vacuum = G4NistManager::Instance()->FindOrBuildMaterial("G4_Galactic");
        std::vector<G4Material *> materials(1, vacuum);
        std::vector<size_t> materialOfOrgan(organCount, 0);
        organOfMaterial.assign(400, 0);
        for (size_t present = 0; present < organsPresent; present++) {
            int organ;
            double density, fractions[13], fractionSum = 0.0;
            header >> organ >> density;
            int elementCount = 0;
            for (double &fraction : fractions) { header >> fraction; fractionSum += fraction; elementCount += fraction > 0; }
            auto *material = new G4Material("organ" + std::to_string(organ), density * g / cm3, elementCount);
            for (int element = 0; element < 13; element++)
                if (fractions[element] > 0) material->AddElement(G4NistManager::Instance()->FindOrBuildElement(symbols[element]), fractions[element] / fractionSum);
            materialOfOrgan[organ] = materials.size();
            materials.push_back(material);
            organOfMaterial[material->GetIndex()] = organ;
        }
        const size_t voxelCount = countX * countY * countZ;
        std::vector<unsigned char> organs(voxelCount);
        std::ifstream(bodyFile + ".raw", std::ios::binary).read(reinterpret_cast<char *>(organs.data()), voxelCount);
        auto *materialIndices = new size_t[voxelCount]; // owned by the geometry until the end of the program
        for (size_t voxel = 0; voxel < voxelCount; voxel++) materialIndices[voxel] = materialOfOrgan[organs[voxel]];

        const G4ThreeVector voxelHalf(sizeX * mm / 2, sizeY * mm / 2, sizeZ * mm / 2);
        boxHalfSize = G4ThreeVector(countX * voxelHalf.x(), countY * voxelHalf.y(), countZ * voxelHalf.z());
        auto *worldVolume = new G4LogicalVolume(new G4Box("world", boxHalfSize.x() + 1 * cm, boxHalfSize.y() + 1 * cm, boxHalfSize.z() + 1 * cm), vacuum, "world");
        auto *world = new G4PVPlacement(nullptr, {}, worldVolume, "world", nullptr, false, 0);
        auto *containerVolume = new G4LogicalVolume(new G4Box("container", boxHalfSize.x(), boxHalfSize.y(), boxHalfSize.z()), vacuum, "container");
        auto *container = new G4PVPlacement(nullptr, {}, containerVolume, "container", worldVolume, false, 0);
        auto *parameterisation = new G4PhantomParameterisation();
        parameterisation->SetVoxelDimensions(voxelHalf.x(), voxelHalf.y(), voxelHalf.z());
        parameterisation->SetNoVoxels(countX, countY, countZ);
        parameterisation->SetMaterials(materials);
        parameterisation->SetMaterialIndices(materialIndices);
        parameterisation->BuildContainerSolid(container);
        parameterisation->CheckVoxelsFillContainer(boxHalfSize.x(), boxHalfSize.y(), boxHalfSize.z());
        parameterisation->SetSkipEqualMaterials(true);
        auto *voxelVolume = new G4LogicalVolume(new G4Box("voxel", voxelHalf.x(), voxelHalf.y(), voxelHalf.z()), vacuum, "voxel");
        auto *voxels = new G4PVParameterised("voxels", voxelVolume, containerVolume, kUndefined, voxelCount, parameterisation);
        voxels->SetRegularStructureId(1);
        return world;
    }
  private:
    std::string bodyFile;
};

struct EventState { int batch = 0, species = 0; double factor = 0.0; };

class IsotropicSource : public G4VUserPrimaryGeneratorAction {
  public:
    IsotropicSource(const Source &sourceBins, EventState &eventState) : source(sourceBins), state(eventState), gun(1) {
        for (int species = 0; species < speciesCount; species++) definitions[species] = G4ParticleTable::GetParticleTable()->FindParticle(speciesNames[species]);
    }
    void GeneratePrimaries(G4Event *event) override {
        const size_t index = std::min<size_t>(std::lower_bound(source.cumulative.begin(), source.cumulative.end(), G4UniformRand()) - source.cumulative.begin(), source.bins.size() - 1);
        const SourceBin &bin = source.bins[index];
        const double energy = bin.energy + (G4UniformRand() - 0.5) * bin.width; // uniform inside the bin
        const double cosine = 2 * G4UniformRand() - 1, azimuth = twopi * G4UniformRand(), sine = std::sqrt(1 - cosine * cosine);
        const G4ThreeVector direction(sine * std::cos(azimuth), sine * std::sin(azimuth), cosine);
        double projectedAreas[3];
        for (int axis = 0; axis < 3; axis++) projectedAreas[axis] = 4 * boxHalfSize[(axis + 1) % 3] * boxHalfSize[(axis + 2) % 3] * std::abs(direction[axis]);
        const double projectedArea = projectedAreas[0] + projectedAreas[1] + projectedAreas[2];
        double choice = G4UniformRand() * projectedArea;
        int face = 0;
        while (face < 2 && choice > projectedAreas[face]) choice -= projectedAreas[face++];
        G4ThreeVector position;
        for (int axis = 0; axis < 3; axis++) position[axis] = axis == face ? (direction[axis] > 0 ? -1 : 1) * boxHalfSize[axis] : (2 * G4UniformRand() - 1) * boxHalfSize[axis];
        state.batch = event->GetEventID() % batchCount;
        state.species = bin.species;
        state.factor = bin.weight * projectedArea / cm2 * radiationWeight(bin.species, energy) / MeV;
        gun.SetParticleDefinition(definitions[bin.species]);
        gun.SetParticleEnergy(energy * MeV);
        gun.SetParticleMomentumDirection(direction);
        gun.SetParticlePosition(position - 1e-3 * mm * direction);
        gun.GeneratePrimaryVertex(event);
    }
  private:
    const Source &source;
    EventState &state;
    G4ParticleGun gun;
    std::array<G4ParticleDefinition *, speciesCount> definitions;
};

class OrganScorer : public G4UserSteppingAction {
  public:
    OrganScorer(EventState &eventState, ScoreTable &scoreTable) : state(eventState), score(scoreTable) {}
    void UserSteppingAction(const G4Step *step) override {
        const double deposit = step->GetTotalEnergyDeposit();
        if (deposit <= 0) return;
        const int organ = organOfMaterial[step->GetPreStepPoint()->GetMaterial()->GetIndex()];
        if (organ > 0) score[scoreIndex(state.batch, state.species, organ)] += state.factor * deposit;
    }
  private:
    EventState &state;
    ScoreTable &score;
};

class ScoreCollector : public G4UserRunAction {
  public:
    explicit ScoreCollector(ScoreTable &scoreTable) : score(scoreTable) {}
    void EndOfRunAction(const G4Run *) override {
        for (size_t index = 0; index < score.size(); index++) totalScore[index] += score[index];
        std::fill(score.begin(), score.end(), 0.0);
    }
  private:
    ScoreTable &score;
};

class BodyActions : public G4VUserActionInitialization {
  public:
    explicit BodyActions(const Source &sourceBins) : source(sourceBins) {}
    void Build() const override {
        auto *state = new EventState;                 // alive until the program ends
        auto *score = new ScoreTable(totalScore.size(), 0.0);
        SetUserAction(new IsotropicSource(source, *state));
        SetUserAction(new OrganScorer(*state, *score));
        SetUserAction(new ScoreCollector(*score));
    }
  private:
    const Source &source;
};

int main(int argumentCount, char **arguments) {
    if (argumentCount != 6) { G4cerr << "Usage: bodyDose bodyFile spectrumFile eventCount outputFile seed" << G4endl; return 1; }
    const Source source = readSource(arguments[2]);
    const int eventCount = std::atoi(arguments[3]);
    if (source.bins.empty() || eventCount < batchCount) { G4cerr << "Empty spectrum or too few events" << G4endl; return 1; }
    G4Random::setTheSeed(std::atol(arguments[5]));
    auto *runManager = G4RunManagerFactory::CreateRunManager(G4RunManagerType::SerialOnly); // several seeds run side by side instead
    runManager->SetUserInitialization(new BodyConstruction(arguments[1]));
    runManager->SetUserInitialization(new QGSP_BERT_HP(0));
    runManager->SetUserInitialization(new BodyActions(source));
    runManager->Initialize();
    runManager->BeamOn(eventCount);
    std::ofstream output(arguments[4]);
    output << "batch,species,organ,weightedEnergy\n";
    for (int batch = 0; batch < batchCount; batch++)
        for (int species = 0; species < speciesCount; species++)
            for (int organ = 1; organ < organCount; organ++) {
                const double value = totalScore[scoreIndex(batch, species, organ)] / (eventCount / double(batchCount));
                if (value > 0) output << batch << "," << speciesNames[species] << "," << organ << "," << value << "\n";
            }
    output.close();
    delete runManager;
    return 0;
}
