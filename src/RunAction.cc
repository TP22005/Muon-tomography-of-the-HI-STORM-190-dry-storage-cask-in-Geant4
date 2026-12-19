#include "RunAction.hh"
#include "GeometryParameters.hh"
#include "PrimaryGeneratorAction.hh"
#include "CosmicFlux.hh"

#include "G4AccumulableManager.hh"
#include "G4AutoLock.hh"
#include "G4Run.hh"
#include "G4SystemOfUnits.hh"

#include <fstream>
#include <iomanip>

namespace B1
{
namespace { G4Mutex csvMutex = G4MUTEX_INITIALIZER; }

RunAction::RunAction()
{
    G4AccumulableManager::Instance()->Register(fComplete);
}

void RunAction::BeginOfRunAction(const G4Run*)
{
    G4AccumulableManager::Instance()->Reset();
    if (!IsMaster()) return;
    PrimaryGeneratorAction::ResetAttempts();

    std::ofstream tracks("muon_tracks.csv", std::ios::trunc);
    if (!tracks)
        G4Exception("RunAction::BeginOfRunAction", "CSV001", FatalException,
                    "Cannot create muon_tracks.csv");
    tracks << "event_id,x1_mm,y1_mm,z1_mm,x2_mm,y2_mm,z2_mm,x3_mm,y3_mm,z3_mm,x4_mm,y4_mm,z4_mm,"
              "E1_GeV,E2_GeV,E3_GeV,E4_GeV,theta_rad,theta_mrad,"
              "edep1_MeV,edep2_MeV,edep3_MeV,edep4_MeV\n";

    std::ofstream source("muon_source.csv", std::ios::trunc);
    source << "event_id,particle,charge,energy_GeV,theta_rad,phi_rad,theta_deg,phi_deg,"
              "dx,dy,dz,x_mm,y_mm,z_mm\n";
}

void RunAction::EndOfRunAction(const G4Run* run)
{
    const G4int n = run->GetNumberOfEvent();
    if (n == 0) return;
    G4AccumulableManager::Instance()->Merge();
    if (!IsMaster()) return;
    const G4int c = fComplete.GetValue();
    G4cout << "\n--------------------End of Global Run-----------------------\n"
           << " Generated muons      : " << n << "\n"
           << " Complete 4-plane tracks: " << c << "  ("
           << 100.0 * c / n << " %)\n"
           << " Generator attempts   : " << PrimaryGeneratorAction::Attempts() << "\n";
    // Equivalent exposure. Attempts are draws from the horizontal-plane flux restricted to cos(theta) <= cmax,
    // azimuth dx < 0 and a part of the 20x20 m source plane: N_full = attempts / (F_angle * F_geom).
    // Phi = horizontal-plane flux 0.1-100 GeV from the same parametrisation (Guan et al.).
    static const double fAngle = CosmicFlux::AngularFraction(Geometry::SourceCosMax);
    static const double phi = CosmicFlux::HorizontalFluxPerM2Min();
    const double nFull = PrimaryGeneratorAction::Attempts() / (fAngle * Geometry::SourceFraction);
    const double minutes = nFull / (phi * 400.0);
    G4cout << " Angular fraction (cos<=" << Geometry::SourceCosMax << "): " << fAngle
           << ", horizontal flux " << phi << " mu/m2/min\n"
           << " Equivalent exposure  : " << minutes << " min (400 m2 plane)\n"
           << "------------------------------------------------------------\n" << G4endl;
    std::ofstream ex("exposure.txt"); ex << run->GetNumberOfEvent() << " " << c << " " << minutes << "\n";
}

void RunAction::WriteMuonTrack(G4int eventID, const std::array<G4ThreeVector, 4>& pos,
                               const std::array<G4double, 4>& en,
                               const std::array<G4double, 4>& ed, G4double theta)
{
    ++fComplete;
    G4AutoLock lock(&csvMutex);
    std::ofstream f("muon_tracks.csv", std::ios::app);
    f << std::setprecision(12) << eventID;
    for (int i = 0; i < 4; ++i)
        f << "," << pos[i].x() / mm << "," << pos[i].y() / mm << "," << pos[i].z() / mm;
    for (int i = 0; i < 4; ++i) f << "," << en[i] / GeV;
    f << "," << theta / rad << "," << theta / mrad;
    for (int i = 0; i < 4; ++i) f << "," << ed[i] / MeV;
    f << "\n";
}
}
