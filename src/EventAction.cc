#include "EventAction.hh"
#include "ProgressReporter.hh"

#include "G4AnalysisManager.hh"
#include "G4Event.hh"
#include "G4SystemOfUnits.hh"

void EventAction::BeginOfEventAction(const G4Event* event) {
  fEventId = event ? event->GetEventID() : -1;
  fRecorded = false;
  fOutcome = "не классифицирован";
  fPosition = {};
  fEnergy = 0.;
  fDepthNm = 0.;
}

void EventAction::RecordPrimaryOutcome(const G4String& outcome,
                                       const G4ThreeVector& position,
                                       G4double energy, G4double depthNm) {
  if (fRecorded) return;
  fRecorded = true;
  fOutcome = outcome;
  fPosition = position;
  fEnergy = energy;
  fDepthNm = depthNm;
}

void EventAction::EndOfEventAction(const G4Event*) {
  auto* analysis = G4AnalysisManager::Instance();
  constexpr auto ntuple = 2;
  analysis->FillNtupleIColumn(ntuple, 0, fEventId);
  analysis->FillNtupleSColumn(ntuple, 1, fOutcome);
  analysis->FillNtupleDColumn(ntuple, 2, fEnergy / MeV);
  analysis->FillNtupleDColumn(ntuple, 3, fPosition.x() / nm);
  analysis->FillNtupleDColumn(ntuple, 4, fPosition.y() / nm);
  analysis->FillNtupleDColumn(ntuple, 5, fDepthNm);
  analysis->AddNtupleRow(ntuple);
  ProgressReporter::MarkEventComplete();
}
