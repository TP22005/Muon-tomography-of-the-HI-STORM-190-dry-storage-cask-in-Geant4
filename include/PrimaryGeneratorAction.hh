#ifndef PrimaryGeneratorAction_h
#define PrimaryGeneratorAction_h 1

#include "G4ParticleGun.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "globals.hh"

#include <sstream>

class G4Event;

namespace B1
{

// Parametrised cosmic-muon generator on a horizontal plane above the cask.
// Muons move downward (-z). Same spectrum/angle/charge model as MuonGenericPhantom.
class PrimaryGeneratorAction : public G4VUserPrimaryGeneratorAction
{
public:
    PrimaryGeneratorAction();
    ~PrimaryGeneratorAction() override;
    void GeneratePrimaries(G4Event*) override;

    // Switched by /cask/gen/saveSource true|false (see ActionInitialization)
    static void SetSaveSource(G4bool v);
    static long long Attempts();
    static void ResetAttempts();

private:
    void FlushBuffer();

    G4ParticleGun* fParticleGun = nullptr;
    std::ostringstream fBuffer;
    G4int fBuffered = 0;
};

}
#endif
