// Validation of multiple Coulomb scattering in Geant4 (FTFP_BERT + G4EmStandardPhysics_option4):
// muons of momentum p cross a slab of material and thickness; the projected angle behind the slab is written out.
// usage: ./highland <G4 material> <thickness_mm> <p_GeV> <N> <out.csv>
#include "FTFP_BERT.hh"
#include "G4EmStandardPhysics_option4.hh"
#include "G4RunManager.hh"
#include "G4Box.hh"
#include "G4LogicalVolume.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4ParticleGun.hh"
#include "G4ParticleTable.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4Step.hh"
#include "G4UserSteppingAction.hh"
#include "G4VUserActionInitialization.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "Randomize.hh"
#include <fstream>
#include <memory>

static std::string gMat; static double gT, gP; static std::ofstream* gOut;

struct Det : G4VUserDetectorConstruction {
    G4VPhysicalVolume* Construct() override {
        auto* nist = G4NistManager::Instance();
        auto* w = new G4LogicalVolume(new G4Box("W", 1 * m, 1 * m, gT + 1 * m), nist->FindOrBuildMaterial("G4_Galactic"), "W");
        auto* pw = new G4PVPlacement(nullptr, {}, w, "W", nullptr, false, 0, true);
        auto* s = new G4LogicalVolume(new G4Box("S", 0.9 * m, 0.9 * m, gT / 2), nist->FindOrBuildMaterial(gMat), "S");
        new G4PVPlacement(nullptr, {}, s, "S", w, false, 0, true);
        return pw;
    }
};
struct Gen : G4VUserPrimaryGeneratorAction {
    G4ParticleGun gun{1};
    Gen() { gun.SetParticleDefinition(G4ParticleTable::GetParticleTable()->FindParticle("mu-"));
            gun.SetParticleMomentumDirection({0, 0, 1}); gun.SetParticlePosition({0, 0, -gT / 2 - 0.5 * m}); }
    void GeneratePrimaries(G4Event* e) override {
        const double m_mu = gun.GetParticleDefinition()->GetPDGMass();
        gun.SetParticleEnergy(std::sqrt(gP * gP * GeV * GeV + m_mu * m_mu) - m_mu); gun.GeneratePrimaryVertex(e); }
};
struct Step : G4UserSteppingAction {
    void UserSteppingAction(const G4Step* st) override {
        auto* tr = st->GetTrack();
        if (tr->GetTrackID() != 1) return;
        auto* post = st->GetPostStepPoint();
        if (post->GetPhysicalVolume() && post->GetPhysicalVolume()->GetName() == "W" &&
            st->GetPreStepPoint()->GetPhysicalVolume()->GetName() == "S") {   // leaving the slab
            const auto d = post->GetMomentumDirection();
            *gOut << std::atan2(d.x(), d.z()) << "," << std::atan2(d.y(), d.z()) << "\n";
            tr->SetTrackStatus(fStopAndKill);
        }
    }
};
struct Act : G4VUserActionInitialization {
    void Build() const override { SetUserAction(new Gen); SetUserAction(new Step); }
};
int main(int argc, char** argv) {
    if (argc < 6) { G4cerr << "usage: highland <material> <thickness_mm> <p_GeV> <N> <out.csv>\n"; return 1; }
    gMat = argv[1]; gT = std::atof(argv[2]) * mm; gP = std::atof(argv[3]); const int n = std::atoi(argv[4]);
    std::ofstream out(argv[5]); gOut = &out; out << "tx,ty\n";
    G4Random::setTheSeed(12345);
    auto* rm = new G4RunManager;
    auto* pl = new FTFP_BERT(0); pl->ReplacePhysics(new G4EmStandardPhysics_option4());
    rm->SetUserInitialization(new Det); rm->SetUserInitialization(pl); rm->SetUserInitialization(new Act);
    rm->Initialize(); rm->BeamOn(n); delete rm; return 0;
}
