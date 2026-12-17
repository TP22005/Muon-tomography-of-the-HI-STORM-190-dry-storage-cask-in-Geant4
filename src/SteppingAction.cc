#include "SteppingAction.hh"
#include "EventAction.hh"

#include "G4LogicalVolume.hh"
#include "G4Step.hh"
#include "G4StepPoint.hh"
#include "G4Track.hh"
#include "G4VPhysicalVolume.hh"

namespace B1
{
void SteppingAction::UserSteppingAction(const G4Step* step)
{
    const auto* pre = step->GetPreStepPoint();
    const auto* pv = pre->GetTouchableHandle()->GetVolume();
    if (!pv || pv->GetLogicalVolume()->GetName() != "Tracker") return;

    const G4int plane = pre->GetTouchableHandle()->GetCopyNumber();

    // Energy deposited in the plane by anything (muon + its delta electrons)
    fEventAction->AddTrackerEdep(plane, step->GetTotalEnergyDeposit());

    // Entry point of the primary muon into the plane
    const auto* track = step->GetTrack();
    const G4int pdg = track->GetDefinition()->GetPDGEncoding();
    if ((pdg == 13 || pdg == -13) && track->GetParentID() == 0 &&
        pre->GetStepStatus() == fGeomBoundary)
        fEventAction->RegisterHit(plane, pre->GetPosition(), pre->GetKineticEnergy());
}
}
