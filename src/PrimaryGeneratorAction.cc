#include "PrimaryGeneratorAction.hh"
#include "GeometryParameters.hh"

#include "G4AutoLock.hh"
#include "G4Event.hh"
#include "G4ParticleTable.hh"
#include "G4PhysicalConstants.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"
#include "Randomize.hh"

#include <atomic>
#include <cmath>
#include <fstream>
#include <iomanip>

namespace B1
{
namespace
{
G4Mutex sourceMutex = G4MUTEX_INITIALIZER;
std::atomic<bool> gSaveSource{true};
}
namespace Gen { std::atomic<long long> attempts{0}; }
namespace {
std::atomic<long long>& gAttempts = Gen::attempts;
}

long long PrimaryGeneratorAction::Attempts() { return Gen::attempts.load(); }
void PrimaryGeneratorAction::ResetAttempts() { Gen::attempts = 0; }
void PrimaryGeneratorAction::SetSaveSource(G4bool v) { gSaveSource = v; }

PrimaryGeneratorAction::PrimaryGeneratorAction()
{
    fParticleGun = new G4ParticleGun(1);
    fParticleGun->SetParticleDefinition(G4ParticleTable::GetParticleTable()->FindParticle("mu-"));
    fParticleGun->SetParticleEnergy(4 * GeV);
    fParticleGun->SetParticleMomentumDirection(G4ThreeVector(0., 0., -1.));

}

PrimaryGeneratorAction::~PrimaryGeneratorAction()
{
    FlushBuffer();
    delete fParticleGun;
}

void PrimaryGeneratorAction::FlushBuffer()
{
    if (fBuffered == 0) return;
    G4AutoLock lock(&sourceMutex);
    std::ofstream out("muon_source.csv", std::ios::app);
    out << fBuffer.str();
    fBuffer.str("");
    fBuffer.clear();
    fBuffered = 0;
}

void PrimaryGeneratorAction::GeneratePrimaries(G4Event* event)
{
    // Charge ratio mu+/mu- = 1.25
    const G4double ratio = 1.25;
    const G4bool positive = G4UniformRand() < ratio / (1.0 + ratio);
    const char* name = positive ? "mu+" : "mu-";
    fParticleGun->SetParticleDefinition(G4ParticleTable::GetParticleTable()->FindParticle(name));

    // Kinetic energy: dN/dE ~ (E+E0)^-gamma on [Emin, Emax] GeV
    const G4double Emin = 0.1, Emax = 100.0, E0 = 3.0, gamma = 2.7;
    const G4double q = 1.0 - gamma;
    const G4double A = std::pow(Emin + E0, q);
    const G4double B = std::pow(Emax + E0, q);
    const G4double energy = std::pow(A + G4UniformRand() * (B - A), 1.0 / q) - E0;
    fParticleGun->SetParticleEnergy(energy * GeV);

    // Restricted-region sampling with straight-line pre-selection.
    // Only muons moving towards -x from x0 >= SourceXMin, cos(theta) <= SourceCosMax,
    // whose straight line crosses all 4 planes (enlarged by AcceptMargin) are tracked.
    // Every attempt is counted so the exposure time can be reconstructed (see RunAction).
    G4double cosTheta, theta, phi, dx, dy, dz, x0, y0;
    const G4double z0 = Geometry::SourceZ;
    const G4double c3 = std::pow(Geometry::SourceCosMax, 3);
    for (;;) {
        ++gAttempts;
        cosTheta = std::cbrt(G4UniformRand() * c3);          // dN/dcos ~ cos^2 on [0, cmax]
        theta = std::acos(cosTheta);
        phi = halfpi + pi * G4UniformRand();                   // dx < 0
        dx = std::sin(theta) * std::cos(phi);
        dy = std::sin(theta) * std::sin(phi);
        dz = -cosTheta;
        x0 = Geometry::SourceXMin + G4UniformRand() * (Geometry::SourceHalfSize - Geometry::SourceXMin);
        y0 = (2.0 * G4UniformRand() - 1.0) * Geometry::SourceYHalf;
        G4bool ok = true;
        for (const auto& pl : Geometry::TrackerPositions) {
            const G4double t = (pl.x - x0) / dx;
            if (t <= 0) { ok = false; break; }
            const G4double y = y0 + t * dy, z = z0 + t * dz;
            if (std::abs(y) > Geometry::TrackerHalfSize + Geometry::AcceptMargin ||
                std::abs(z - pl.z) > Geometry::TrackerHalfSize + Geometry::AcceptMargin) { ok = false; break; }
        }
        if (ok) break;
    }
    fParticleGun->SetParticleMomentumDirection(G4ThreeVector(dx, dy, dz));
    fParticleGun->SetParticlePosition(G4ThreeVector(x0, y0, z0));

    if (gSaveSource) {
        fBuffer << std::setprecision(12) << event->GetEventID() << "," << name << ","
                << (positive ? 1 : -1) << "," << energy << "," << theta << "," << phi << ","
                << theta / deg << "," << phi / deg << "," << dx << "," << dy << "," << dz << ","
                << x0 / mm << "," << y0 / mm << "," << z0 / mm << "\n";
        if (++fBuffered >= 5000) FlushBuffer();
    }

    fParticleGun->GeneratePrimaryVertex(event);
}

} // namespace B1
