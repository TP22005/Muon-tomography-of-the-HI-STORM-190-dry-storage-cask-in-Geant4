#ifndef EventAction_h
#define EventAction_h 1
#include "G4ThreeVector.hh"
#include "G4UserEventAction.hh"
#include "globals.hh"
#include <array>

namespace B1
{
class RunAction;

class EventAction : public G4UserEventAction
{
public:
    explicit EventAction(RunAction* runAction);
    ~EventAction() override = default;
    void BeginOfEventAction(const G4Event*) override;
    void EndOfEventAction(const G4Event*) override;

    void RegisterHit(G4int plane, const G4ThreeVector& position, G4double kineticEnergy);
    void AddTrackerEdep(G4int plane, G4double edep);

private:
    RunAction* fRunAction = nullptr;
    std::array<G4bool, 4> fHit{};
    std::array<G4ThreeVector, 4> fPosition{};
    std::array<G4double, 4> fEnergy{};
    std::array<G4double, 4> fEdep{};
};
}
#endif
