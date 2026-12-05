#include "SteppingAction.hh"
#include "DetectorConstruction.hh"
#include "EventAction.hh"
#include "RadiationRun.hh"
#include "SiliconDamageEstimator.hh"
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
#include "G4VProcess.hh"
#include "G4ProcessType.hh"
#include "G4VPhysicalVolume.hh"

SteppingAction::SteppingAction(const DetectorConstruction* detector, bool diagnostic_niel,
                               EventAction* eventAction)
    : fDetector(detector), fNIEL(diagnostic_niel ? new G4NIELCalculator(
          new G4ICRU49NuclearStoppingModel(), 0) : nullptr),
      fDiagnosticNIEL(diagnostic_niel), fEventAction(eventAction) {
  if (detector->Config().silicon_niel_mode == "si_proton_hybrid_v1")
    fSiliconDamage = new SiliconDamageEstimator(detector->Config());
}

// G4NIELCalculator deliberately does not own the model pointer.  The model
// lifetime is tied to the Geant4 physics teardown; releasing it here can race
// with worker/analysis teardown in some Geant4 builds, so keep this diagnostic
// helper alive until process exit.
SteppingAction::~SteppingAction() { delete fSiliconDamage; }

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
  if (!post->GetPhysicalVolume() && fEventAction) {
    fEventAction->RecordEscapedKineticEnergy(post->GetKineticEnergy());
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
  double siCoulomb = 0., siHadronic = 0., unsupportedPathNm = 0.;
  if (fSiliconDamage && track->GetTrackID() == 1) {
    // Integrate response along the actual primary trajectory. A hadronic
    // interaction at the END of the step may kill the proton or transfer a
    // large discrete energy, so do not average its post-collision energy over
    // the preceding path. This estimator is separate from actual Edep/NIEL.
    const auto* process = post->GetProcessDefinedStep();
    const bool hadronicStep = process && process->GetProcessType() == fHadronic;
    const double preEnergy = pre->GetKineticEnergy()/MeV;
    const double postEnergy = post->GetKineticEnergy()/MeV;
    const double sampleEnergy = hadronicStep ? preEnergy : .5*(preEnergy+postEnergy);
    double c = 0., h = 0.;
    const bool endpointsCovered = preEnergy >= .05 && preEnergy <= 10. &&
        (hadronicStep || (postEnergy >= .05 && postEnergy <= 10.));
    if (endpointsCovered && fSiliconDamage->Evaluate(sampleEnergy, c, h)) {
      const double areaDensity = (pre->GetMaterial()->GetDensity()/(g/cm3)) *
                                 (step->GetStepLength()/cm);
      siCoulomb = c*areaDensity*MeV;
      siHadronic = h*areaDensity*MeV;
    } else {
      unsupportedPathNm = step->GetStepLength()/nm;
    }
  }
  if (auto* scored = dynamic_cast<RadiationRun*>(
          G4RunManager::GetRunManager()->GetNonConstCurrentRun())) {
    scored->ScoreStep(layer, depthBin, edep / MeV, niel / MeV,
                      nielTransport / MeV, (edep - nielTransport) / MeV,
                      track->GetTrackID() == 1, siCoulomb / MeV,
                      siHadronic / MeV, unsupportedPathNm);
  }
  if (fEventAction) {
    fEventAction->RecordStep(layer, edep, niel, nielTransport,
                              edep - nielTransport, track->GetTrackID() == 1,
                              siCoulomb, siHadronic);
    if (track->GetTrackID() == 1) {
      fEventAction->RecordPrimaryTransportStep(layer, step->GetStepLength(),
                                                pre->GetKineticEnergy(),
                                                post->GetKineticEnergy(), depth);
    }
  }
  if (fDetector->Config().recoil_recording) {
    const auto* secondaries = step->GetSecondaryInCurrentStep();
    if (secondaries) {
      auto* analysis = G4AnalysisManager::Instance();
      const auto eventId = G4EventManager::GetEventManager()->GetConstCurrentEvent()->GetEventID();
      for (const auto* secondary : *secondaries) {
        const auto* definition = secondary->GetDefinition();
        if (!definition || definition->GetParticleType() != "nucleus") continue;
        analysis->FillNtupleIColumn(5, 0, eventId);
        analysis->FillNtupleIColumn(5, 1, track->GetTrackID());
        analysis->FillNtupleIColumn(5, 2, layer);
        analysis->FillNtupleSColumn(5, 3, layerSpec.name);
        analysis->FillNtupleSColumn(5, 4, definition->GetParticleName());
        analysis->FillNtupleIColumn(5, 5, definition->GetAtomicNumber());
        analysis->FillNtupleIColumn(5, 6, definition->GetAtomicMass());
        analysis->FillNtupleDColumn(5, 7, secondary->GetKineticEnergy() / MeV);
        analysis->FillNtupleDColumn(5, 8, secondary->GetKineticEnergy() / MeV);
        analysis->FillNtupleDColumn(5, 9, depth);
        const auto* process = secondary->GetCreatorProcess();
        analysis->FillNtupleSColumn(5, 10, process ? process->GetProcessName() : "unknown");
        analysis->AddNtupleRow(5);
      }
    }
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
