#include "EventAction.hh"
#include "ProgressReporter.hh"

#include "G4AnalysisManager.hh"
#include "G4Event.hh"
#include "G4RunManager.hh"
#include "G4SystemOfUnits.hh"

#include <algorithm>

EventAction::EventAction(std::size_t layer_count) : fLayerScores(layer_count) {}

void EventAction::BeginOfEventAction(const G4Event* event) {
  fEventId = event ? event->GetEventID() : -1;
  fRecorded = false;
  fOutcome = "не классифицирован";
  fPosition = {};
  fEnergy = 0.;
  fDepthNm = 0.;
  fPrimaryPathNm = 0.;
  fPrimaryKineticLoss = 0.;
  fPrimaryMaxDepthNm = 0.;
  fPrimaryTerminalLayer = -1;
  fEscapedKineticEnergy = 0.;
  for (auto& score : fLayerScores) score = RadiationScore{};
}

void EventAction::RecordEscapedKineticEnergy(G4double kinetic_energy) {
  // This is deliberately kinetic energy only.  The resulting balance check is
  // an EM-slab diagnostic, not a nuclear Q-value or rest-mass accounting.
  fEscapedKineticEnergy += kinetic_energy / MeV;
}

void EventAction::RecordPrimaryTransportStep(int layer, G4double step_length,
                                             G4double pre_kinetic,
                                             G4double post_kinetic,
                                             G4double depth_nm) {
  fPrimaryPathNm += step_length / nm;
  fPrimaryKineticLoss += (pre_kinetic - post_kinetic) / MeV;
  fPrimaryMaxDepthNm = std::max(fPrimaryMaxDepthNm, depth_nm);
  fPrimaryTerminalLayer = layer;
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

void EventAction::RecordStep(int layer, G4double edep, G4double niel_diagnostic,
                             G4double niel_transport, G4double edep_ionizing,
                             G4bool primary, G4double si_coulomb, G4double si_hadronic) {
  if (layer < 0 || static_cast<std::size_t>(layer) >= fLayerScores.size()) return;
  auto& score = fLayerScores.at(static_cast<std::size_t>(layer));
  score.edep_MeV += edep / MeV;
  score.niel_diagnostic_MeV += niel_diagnostic / MeV;
  score.niel_transport_MeV += niel_transport / MeV;
  score.edep_ionizing_MeV += edep_ionizing / MeV;
  score.si_coulomb_MeV += si_coulomb / MeV;
  score.si_hadronic_MeV += si_hadronic / MeV;
  if (primary) {
    score.primary_niel_diagnostic_MeV += niel_diagnostic / MeV;
    score.primary_niel_transport_MeV += niel_transport / MeV;
  }
}

void EventAction::EndOfEventAction(const G4Event*) {
  if (auto* run = dynamic_cast<RadiationRun*>(
          G4RunManager::GetRunManager()->GetNonConstCurrentRun())) {
    for (std::size_t layer = 0; layer < fLayerScores.size(); ++layer)
      run->ScoreEvent(static_cast<int>(layer), fLayerScores[layer]);
  }
  auto* analysis = G4AnalysisManager::Instance();
  constexpr auto ntuple = 2;
  analysis->FillNtupleIColumn(ntuple, 0, fEventId);
  analysis->FillNtupleSColumn(ntuple, 1, fOutcome);
  analysis->FillNtupleDColumn(ntuple, 2, fEnergy / MeV);
  analysis->FillNtupleDColumn(ntuple, 3, fPosition.x() / nm);
  analysis->FillNtupleDColumn(ntuple, 4, fPosition.y() / nm);
  analysis->FillNtupleDColumn(ntuple, 5, fDepthNm);
  analysis->FillNtupleDColumn(ntuple, 6, fPrimaryPathNm);
  analysis->FillNtupleDColumn(ntuple, 7, fPrimaryKineticLoss);
  analysis->FillNtupleDColumn(ntuple, 8, fPrimaryMaxDepthNm);
  analysis->FillNtupleIColumn(ntuple, 9, fPrimaryTerminalLayer);
  analysis->FillNtupleDColumn(ntuple, 10, fEscapedKineticEnergy);
  analysis->AddNtupleRow(ntuple);
  double totalIonizing = 0.;
  double totalNielTransport = 0.;
  for (const auto& score : fLayerScores) {
    totalIonizing += score.edep_ionizing_MeV;
    totalNielTransport += score.niel_transport_MeV;
  }
  ProgressReporter::MarkEventComplete(totalIonizing, totalNielTransport);
}
