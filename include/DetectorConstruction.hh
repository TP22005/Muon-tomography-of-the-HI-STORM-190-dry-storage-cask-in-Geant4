#ifndef DetectorConstruction_h
#define DetectorConstruction_h 1

#include "G4GenericMessenger.hh"
#include "G4VUserDetectorConstruction.hh"
#include "globals.hh"

#include <memory>
#include <set>

class G4VPhysicalVolume;

namespace B1
{

class DetectorConstruction : public G4VUserDetectorConstruction
{
public:
    DetectorConstruction();
    ~DetectorConstruction() override = default;

    G4VPhysicalVolume* Construct() override;

    // Macro commands (must be issued before /run/initialize):
    //   /cask/missingAssembly <index>   remove assembly #index (0..30); -1 = restore all
    void MissingAssembly(G4int index);
    //   /cask/empty true                remove ALL assemblies (empty cask)
    void SetEmpty(G4bool v) { fEmpty = v; }
    //   /cask/dummyMaterial G4_Pb       material of the dummy (G4_Pb or G4_STAINLESS-STEEL)
    //   /cask/dummyAssembly <index>     replace assembly #index by a dummy of the SAME MASS
    //                                   (same cross-section; length shortened if the material is denser,
    //                                    capped at the real assembly length if it is lighter)
    void SetDummyMaterial(G4String m) { fDummyMaterial = m; }
    void DummyAssembly(G4int index);

private:
    std::set<G4int> fMissing;
    std::set<G4int> fDummy;
    G4bool fEmpty = false;
    G4String fDummyMaterial = "G4_Pb";
    std::unique_ptr<G4GenericMessenger> fMessenger;
};

}

#endif
