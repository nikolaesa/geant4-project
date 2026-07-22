#include "SteppingAction.hh"
#include "DetectorConstruction.hh"
#include "EventAction.hh"
#include "RadiationRun.hh"
#include "G4AnalysisManager.hh"
#include "G4EventManager.hh"
#include "G4ICRU49NuclearStoppingModel.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4NIELCalculator.hh"
#include "G4RunManager.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4VPhysicalVolume.hh"

SteppingAction::SteppingAction(const DetectorConstruction* detector, bool diagnostic_niel,
                               EventAction* eventAction)
    : fDetector(detector), fNIEL(diagnostic_niel ? new G4NIELCalculator(
          new G4ICRU49NuclearStoppingModel(), 0) : nullptr),
      fDiagnosticNIEL(diagnostic_niel), fEventAction(eventAction) {}

// G4NIELCalculator deliberately does not own the model pointer.  The model
// lifetime is tied to the Geant4 physics teardown; releasing it here can race
// with worker/analysis teardown in some Geant4 builds, so keep this diagnostic
// helper alive until process exit.
SteppingAction::~SteppingAction() = default;

void SteppingAction::UserSteppingAction(const G4Step* step) {
  const auto* pre = step->GetPreStepPoint();
  const auto* post = step->GetPostStepPoint();
  const auto* track = step->GetTrack();
  // Classify the primary at the stack boundary.  These categories are shown in
  // the browser legend and are based on actual Geant4 transport, not a range
  // approximation. The present UI source is +z.
  if (track->GetTrackID() == 1 && fEventAction) {
    const auto half = 0.5 * fDetector->StackThicknessNm() * nm;
    const auto pos = post->GetPosition();
    const auto depth = (pos.z() + half) / nm;
    if (!post->GetPhysicalVolume()) {
      if (pos.z() >= half) fEventAction->RecordPrimaryOutcome("прошёл", pos, post->GetKineticEnergy(), depth);
      else if (pos.z() <= -half) fEventAction->RecordPrimaryOutcome("отразился", pos, post->GetKineticEnergy(), depth);
      else fEventAction->RecordPrimaryOutcome("вышел сбоку", pos, post->GetKineticEnergy(), depth);
    } else if (track->GetTrackStatus() == fStopAndKill) {
      fEventAction->RecordPrimaryOutcome("остановился", pos, post->GetKineticEnergy(), depth);
    }
  }
  const auto* volume = pre->GetPhysicalVolume();
  if (!volume) return;
  const auto layer = fDetector->FindLayer(volume->GetLogicalVolume());
  if (layer < 0) return;
  const auto& layerSpec = fDetector->Layers().at(static_cast<std::size_t>(layer));
  const auto edep = step->GetTotalEnergyDeposit();
  const auto nielTransport = step->GetNonIonizingEnergyDeposit();
  const auto niel = fDiagnosticNIEL ? fNIEL->ComputeNIEL(step) : nielTransport;
  const auto zmid = 0.5 * (pre->GetPosition().z() + step->GetPostStepPoint()->GetPosition().z());
  const auto depth = (zmid + 0.5 * fDetector->StackThicknessNm() * nm) / nm;
  const auto stepLength = step->GetStepLength() / nm;
  const auto localDepth = depth - fDetector->LayerStartNm(layer);
  const auto thickness = fDetector->LayerThicknessNm(layer);
  const auto depthBin = static_cast<int>(localDepth / thickness * fDetector->Config().depth_bins);
  if (auto* scored = dynamic_cast<RadiationRun*>(
          G4RunManager::GetRunManager()->GetNonConstCurrentRun())) {
    scored->ScoreStep(layer, depthBin, edep / MeV, niel / MeV,
                      nielTransport / MeV, (edep - nielTransport) / MeV);
  }
  const auto eventId = G4EventManager::GetEventManager()->GetConstCurrentEvent()->GetEventID();
  if (fDetector->Config().track_sample_events >= 0 &&
      eventId >= fDetector->Config().track_sample_events) return;
  auto* analysis = G4AnalysisManager::Instance();
  const auto ntuple = 0;
  analysis->FillNtupleIColumn(ntuple, 0, eventId);
  analysis->FillNtupleIColumn(ntuple, 1, step->GetTrack()->GetTrackID());
  analysis->FillNtupleIColumn(ntuple, 2, layer);
  analysis->FillNtupleSColumn(ntuple, 3, layerSpec.name);
  analysis->FillNtupleSColumn(ntuple, 4, step->GetTrack()->GetDefinition()->GetParticleName());
  analysis->FillNtupleDColumn(ntuple, 5, depth);
  analysis->FillNtupleDColumn(ntuple, 6, stepLength);
  analysis->FillNtupleDColumn(ntuple, 7, edep / MeV);
  analysis->FillNtupleDColumn(ntuple, 8, niel / MeV);
  analysis->FillNtupleDColumn(ntuple, 9, nielTransport / MeV);
  analysis->FillNtupleDColumn(ntuple, 10, (edep - nielTransport) / MeV);
  analysis->FillNtupleDColumn(ntuple, 11, pre->GetKineticEnergy() / MeV);
  analysis->FillNtupleDColumn(ntuple, 12, step->GetPostStepPoint()->GetKineticEnergy() / MeV);
  analysis->FillNtupleDColumn(ntuple, 13, pre->GetPosition().x() / nm);
  analysis->FillNtupleDColumn(ntuple, 14, pre->GetPosition().y() / nm);
  analysis->AddNtupleRow(ntuple);
}
