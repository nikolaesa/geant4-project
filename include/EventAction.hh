#pragma once

#include "G4UserEventAction.hh"
#include "G4ThreeVector.hh"
#include "globals.hh"

class G4Event;

class EventAction final : public G4UserEventAction {
public:
  EventAction() = default;
  void BeginOfEventAction(const G4Event*) override;
  void EndOfEventAction(const G4Event*) override;
  void RecordPrimaryOutcome(const G4String& outcome, const G4ThreeVector& position,
                            G4double energy, G4double depthNm);

private:
  G4int fEventId = -1;
  G4bool fRecorded = false;
  G4String fOutcome = "не классифицирован";
  G4ThreeVector fPosition;
  G4double fEnergy = 0.;
  G4double fDepthNm = 0.;
};
