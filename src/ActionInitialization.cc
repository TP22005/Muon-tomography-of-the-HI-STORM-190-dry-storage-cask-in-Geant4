#include "ActionInitialization.hh"
#include "EventAction.hh"
#include "PrimaryGeneratorAction.hh"
#include "RunAction.hh"
#include "SteppingAction.hh"

namespace B1
{
ActionInitialization::ActionInitialization()
{
    fMessenger = std::make_unique<G4GenericMessenger>(this, "/cask/gen/", "Muon generator");
    fMessenger->DeclareMethod("saveSource", &ActionInitialization::SetSaveSource,
                              "Write muon_source.csv with all generated muons (true/false)");
}

void ActionInitialization::SetSaveSource(G4bool v) { PrimaryGeneratorAction::SetSaveSource(v); }

void ActionInitialization::BuildForMaster() const { SetUserAction(new RunAction); }

void ActionInitialization::Build() const
{
    SetUserAction(new PrimaryGeneratorAction);
    auto* runAction = new RunAction;
    SetUserAction(runAction);
    auto* eventAction = new EventAction(runAction);
    SetUserAction(eventAction);
    SetUserAction(new SteppingAction(eventAction));
}
}
