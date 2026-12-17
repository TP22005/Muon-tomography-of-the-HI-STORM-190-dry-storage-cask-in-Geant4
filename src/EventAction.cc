#include "EventAction.hh"
#include "RunAction.hh"

#include "G4Event.hh"
#include "G4SystemOfUnits.hh"
#include <cmath>

namespace B1
{
EventAction::EventAction(RunAction* runAction) : fRunAction(runAction) {}

void EventAction::BeginOfEventAction(const G4Event*)
{
    fHit.fill(false);
    fPosition.fill(G4ThreeVector());
    fEnergy.fill(0.);
    fEdep.fill(0.);
}

void EventAction::RegisterHit(G4int plane, const G4ThreeVector& position, G4double energy)
{
    if (plane < 0 || plane >= 4 || fHit[plane]) return;
    fHit[plane] = true;
    fPosition[plane] = position;
    fEnergy[plane] = energy;
}

void EventAction::AddTrackerEdep(G4int plane, G4double edep)
{
    if (plane >= 0 && plane < 4) fEdep[plane] += edep;
}

void EventAction::EndOfEventAction(const G4Event* event)
{
    // Only muons that crossed all four planes are recorded
    for (G4int i = 0; i < 4; ++i) if (!fHit[i]) return;

    // Planes 0,1 = left pair, 2,3 = right pair. For a muon crossing in either direction
    // both vectors below point to the same side, so the angle between them is unaffected.
    const G4ThreeVector in = fPosition[1] - fPosition[0];
    const G4ThreeVector out = fPosition[3] - fPosition[2];
    if (in.mag2() == 0. || out.mag2() == 0.) return;

    const G4double theta = std::atan2(in.cross(out).mag(), in.dot(out));
    fRunAction->WriteMuonTrack(event->GetEventID(), fPosition, fEnergy, fEdep, theta);
}
}
