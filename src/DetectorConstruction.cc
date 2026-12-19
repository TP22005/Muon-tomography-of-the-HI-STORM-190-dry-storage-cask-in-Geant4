#include "DetectorConstruction.hh"
#include "GeometryParameters.hh"

#include "G4Box.hh"
#include "G4Colour.hh"
#include "G4LogicalVolume.hh"
#include "G4NistManager.hh"
#include "G4Material.hh"
#include "G4PVPlacement.hh"
#include "G4Polyhedra.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"
#include "G4Tubs.hh"
#include "G4VisAttributes.hh"

#include <cmath>
#include <cstddef>
#include <string>

namespace B1
{

DetectorConstruction::DetectorConstruction()
{
    fMessenger = std::make_unique<G4GenericMessenger>(
        this, "/cask/", "Cask configuration");
    auto& cmd = fMessenger->DeclareMethod(
        "missingAssembly", &DetectorConstruction::MissingAssembly,
        "Remove fuel assembly with this index (0..30); -1 restores all");
    cmd.SetParameterName("index", false);
    cmd.SetStates(G4State_PreInit);
    fMessenger->DeclareMethod("empty", &DetectorConstruction::SetEmpty,
                              "Remove all fuel assemblies (empty cask)").SetStates(G4State_PreInit);
    fMessenger->DeclareMethod("dummyMaterial", &DetectorConstruction::SetDummyMaterial,
                              "Dummy material: G4_Pb or G4_STAINLESS-STEEL").SetStates(G4State_PreInit);
    fMessenger->DeclareMethod("dummyAssembly", &DetectorConstruction::DummyAssembly,
                              "Replace assembly <index> by a dummy of equal mass").SetStates(G4State_PreInit);
}

void DetectorConstruction::DummyAssembly(G4int index)
{
    if (index < 0 || index >= static_cast<G4int>(Geometry::HexPositions.size())) {
        G4cerr << "/cask/dummyAssembly: index out of range" << G4endl; return;
    }
    fDummy.insert(index);
}

void DetectorConstruction::MissingAssembly(G4int index)
{
    if (index < 0) { fMissing.clear(); return; }
    if (index >= static_cast<G4int>(Geometry::HexPositions.size())) {
        G4cerr << "/cask/missingAssembly: index out of range" << G4endl;
        return;
    }
    fMissing.insert(index);
}

G4VPhysicalVolume* DetectorConstruction::Construct()
{
    namespace P = Geometry;
    auto* nist = G4NistManager::Instance();
    const G4bool checkOverlaps = true;

    // ---------------- World ----------------
    auto* air = nist->FindOrBuildMaterial(P::EnvironmentMaterial);
    auto* solidWorld = new G4Box("World", P::WorldHalfXY, P::WorldHalfXY, P::WorldHalfZ);
    auto* logicWorld = new G4LogicalVolume(solidWorld, air, "World");
    auto* physWorld = new G4PVPlacement(nullptr, {}, logicWorld, "World",
                                        nullptr, false, 0, checkOverlaps);
    logicWorld->SetVisAttributes(G4VisAttributes::GetInvisible());

    // ---------------- Visual attributes ----------------
    auto* steelVis = new G4VisAttributes(G4Colour(0.2, 0.4, 0.8, 0.4));
    auto* concreteVis = new G4VisAttributes(G4Colour(0.7, 0.7, 0.7, 0.3));
    auto* shellVis = new G4VisAttributes(G4Colour(0.2, 0.8, 0.3));
    auto* coreVis = new G4VisAttributes(G4Colour(0.2, 0.2, 0.95));
    auto* trackerVis = new G4VisAttributes(G4Colour(0.0, 0.8, 0.0, 0.3));
    steelVis->SetForceSolid(true);
    concreteVis->SetForceSolid(true);
    shellVis->SetForceWireframe(true);
    coreVis->SetForceSolid(true);
    trackerVis->SetForceSolid(true);

    // ---------------- Cask cylinders ----------------
    for (std::size_t i = 0; i < P::Cylinders.size(); ++i) {
        const auto& c = P::Cylinders[i];
        auto* material = nist->FindOrBuildMaterial(c.material);
        auto* solid = new G4Tubs(c.name + "Solid", c.innerRadius, c.outerRadius,
                                 c.height / 2.0, 0.0 * deg, 360.0 * deg);
        auto* logic = new G4LogicalVolume(solid, material, c.name + "Logical");
        new G4PVPlacement(nullptr, G4ThreeVector(c.position.x, c.position.y, c.position.z),
                          logic, c.name, logicWorld, false, static_cast<G4int>(i), checkOverlaps);
        logic->SetVisAttributes(c.material == "G4_CONCRETE" ? concreteVis : steelVis);
    }

    // ---------------- Fuel assemblies ----------------
    // NOTE: for G4Polyhedra the radius is the distance to the flat side (apothem);
    // corners lie on the +x axis for phiStart = 0.
    // Homogenised VVER-1000 assembly: total mass fixed to P::AssemblyMass, mass fractions from the
    // Westinghouse RWFA weight datasheet (UO2 550.9, Zr alloys 145.459, steel+Inconel 65.179 of 761.538 kg).
    G4Material* shellMaterial = nullptr;
    if (P::HexShell.material == "VVER1000_FA_HOMOG") {
        const G4double volume = 2.0 * std::sqrt(3.0) * P::HexShell.outerRadius * P::HexShell.outerRadius * P::HexShell.height;
        const G4double rho = P::AssemblyMass / volume;
        shellMaterial = new G4Material("VVER1000_FA_HOMOG", rho, 3);
        shellMaterial->AddMaterial(nist->FindOrBuildMaterial("G4_URANIUM_OXIDE"), 0.72340);
        shellMaterial->AddMaterial(nist->FindOrBuildMaterial("G4_Zr"), 0.19101);
        shellMaterial->AddMaterial(nist->FindOrBuildMaterial("G4_STAINLESS-STEEL"), 0.08559);
        G4cout << "Assembly material VVER1000_FA_HOMOG: density " << rho / (g / cm3) << " g/cm3, mass "
               << P::AssemblyMass / kg << " kg" << G4endl;
    } else {
        shellMaterial = nist->FindOrBuildMaterial(P::HexShell.material);
    }
    const G4bool hasCore = P::HexCore.height > 0.0;
    auto* coreMaterial = nist->FindOrBuildMaterial(P::HexCore.material);

    G4double shellZ[2] = {-P::HexShell.height / 2.0, P::HexShell.height / 2.0};
    G4double coreZ[2] = {-P::HexCore.height / 2.0, P::HexCore.height / 2.0};
    G4double zeroR[2] = {0.0, 0.0};
    G4double shellR[2] = {P::HexShell.outerRadius, P::HexShell.outerRadius};
    G4double coreR[2] = {P::HexCore.outerRadius, P::HexCore.outerRadius};

    auto* solidHexShell = new G4Polyhedra("HexShellSolid", 0.0 * deg, 360.0 * deg, 6, 2,
                                          shellZ, zeroR, shellR);
    auto* logicHexShell = new G4LogicalVolume(solidHexShell, shellMaterial, "HexShellLogical");
    logicHexShell->SetVisAttributes(shellVis);
    if (hasCore) {
        auto* solidHexCore = new G4Polyhedra("HexCoreSolid", 0.0 * deg, 360.0 * deg, 6, 2,
                                             coreZ, zeroR, coreR);
        auto* logicHexCore = new G4LogicalVolume(solidHexCore, coreMaterial, "HexCoreLogical");
        new G4PVPlacement(nullptr, {}, logicHexCore, "HexCore", logicHexShell,
                          false, 0, checkOverlaps);
        logicHexCore->SetVisAttributes(coreVis);
    }

    for (std::size_t i = 0; i < P::HexPositions.size(); ++i) {
        if (fEmpty || fMissing.count(static_cast<G4int>(i))) continue;   // missing assembly
        const auto& pos = P::HexPositions[i];
        if (fDummy.count(static_cast<G4int>(i))) {
            // dummy of equal mass: same hexagonal cross-section as the real assembly envelope
            const G4double sq3 = std::sqrt(3.0);
            const G4double aShell = 2 * sq3 * P::HexShell.outerRadius * P::HexShell.outerRadius;
            const G4double aCore = hasCore ? 2 * sq3 * P::HexCore.outerRadius * P::HexCore.outerRadius : 0.0;
            const G4double vCore = aCore * (hasCore ? P::HexCore.height : 0.0);
            const G4double vShell = aShell * P::HexShell.height - vCore;
            const G4double mass = vCore * coreMaterial->GetDensity() + vShell * shellMaterial->GetDensity();
            auto* dm = nist->FindOrBuildMaterial(fDummyMaterial);
            G4double h = mass / (dm->GetDensity() * aShell);
            const G4double hFull = P::HexShell.height;
            const G4bool capped = h > hFull;
            if (capped) h = hFull;
            G4cout << "Dummy assembly #" << i << ": " << fDummyMaterial << ", length " << h / mm
                   << " mm, mass " << h * aShell * dm->GetDensity() / kg << " kg (real assembly "
                   << mass / kg << " kg)" << (capped ? "  [capped at real length: lighter than real]" : "")
                   << G4endl;
            G4double dz[2] = {-h / 2, h / 2}; G4double dr[2] = {P::HexShell.outerRadius, P::HexShell.outerRadius};
            auto* sd = new G4Polyhedra("DummySolid" + std::to_string(i), 0.0 * deg, 360.0 * deg, 6, 2, dz, zeroR, dr);
            auto* ld = new G4LogicalVolume(sd, dm, "DummyLogical" + std::to_string(i));
            auto* dv = new G4VisAttributes(G4Colour(0.9, 0.1, 0.1)); dv->SetForceSolid(true); ld->SetVisAttributes(dv);
            new G4PVPlacement(nullptr, G4ThreeVector(pos.x, pos.y, pos.z), ld, "HexDummy", logicWorld,
                              false, static_cast<G4int>(i), checkOverlaps);
            continue;
        }
        new G4PVPlacement(nullptr, G4ThreeVector(pos.x, pos.y, pos.z), logicHexShell,
                          "HexSample", logicWorld, false, static_cast<G4int>(i), checkOverlaps);
    }

    // ---------------- Tracking planes ----------------
    auto* trackerMaterial = nist->FindOrBuildMaterial(P::TrackerMaterial);
    auto* solidTracker = new G4Box("Tracker", P::TrackerHalfThickness,
                                   P::TrackerHalfSize, P::TrackerHalfSize);
    auto* logicTracker = new G4LogicalVolume(solidTracker, trackerMaterial, "Tracker");
    logicTracker->SetVisAttributes(trackerVis);
    for (G4int i = 0; i < 4; ++i) {
        const auto& p = P::TrackerPositions[i];
        new G4PVPlacement(nullptr, G4ThreeVector(p.x, p.y, p.z), logicTracker,
                          "Tracker", logicWorld, false, i, checkOverlaps);
    }

    return physWorld;
}

} // namespace B1
