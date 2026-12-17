#ifndef RunAction_h
#define RunAction_h 1
#include "G4Accumulable.hh"
#include "G4ThreeVector.hh"
#include "G4UserRunAction.hh"
#include "globals.hh"
#include <array>

class G4Run;

namespace B1
{
class RunAction : public G4UserRunAction
{
public:
    RunAction();
    ~RunAction() override = default;
    void BeginOfRunAction(const G4Run*) override;
    void EndOfRunAction(const G4Run*) override;

    void WriteMuonTrack(G4int eventID, const std::array<G4ThreeVector, 4>& positions,
                        const std::array<G4double, 4>& energies,
                        const std::array<G4double, 4>& edeps, G4double theta);
private:
    G4Accumulable<G4int> fComplete{0};
};
}
#endif
