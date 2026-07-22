#include "RunAction.hh"
#include "RadiationRun.hh"
#include "G4AnalysisManager.hh"
#include "G4Run.hh"
#include "G4SystemOfUnits.hh"
#include "G4Threading.hh"
#include "G4ios.hh"
#include <filesystem>

RunAction::RunAction(const SimulationConfig& config) : fConfig(config) {}

G4Run* RunAction::GenerateRun() {
  return new RadiationRun(fConfig.layers.size(), fConfig.depth_bins);
}

void RunAction::BeginOfRunAction(const G4Run*) {
  std::filesystem::create_directories(".");
  auto* analysis = G4AnalysisManager::Instance();
  analysis->SetDefaultFileType("csv");
  analysis->SetVerboseLevel(0);
  analysis->SetNtupleMerging(true);
  analysis->OpenFile("transport");
  fStepsNtuple = analysis->CreateNtuple("steps", "Geant4 step-level transport");
  analysis->CreateNtupleIColumn(fStepsNtuple, "event");
  analysis->CreateNtupleIColumn(fStepsNtuple, "track");
  analysis->CreateNtupleIColumn(fStepsNtuple, "layer");
  analysis->CreateNtupleSColumn(fStepsNtuple, "layer_name");
  analysis->CreateNtupleSColumn(fStepsNtuple, "particle");
  analysis->CreateNtupleDColumn(fStepsNtuple, "depth_nm");
  analysis->CreateNtupleDColumn(fStepsNtuple, "step_nm");
  analysis->CreateNtupleDColumn(fStepsNtuple, "edep_MeV");
  analysis->CreateNtupleDColumn(fStepsNtuple, "niel_diagnostic_MeV");
  analysis->CreateNtupleDColumn(fStepsNtuple, "niel_transport_MeV");
  analysis->CreateNtupleDColumn(fStepsNtuple, "edep_ionizing_MeV");
  analysis->CreateNtupleDColumn(fStepsNtuple, "pre_kinetic_MeV");
  analysis->CreateNtupleDColumn(fStepsNtuple, "post_kinetic_MeV");
  // Transverse coordinates make it possible to render a small, genuine
  // Geant4 track sample in the local 3D interface (not a synthetic beam).
  analysis->CreateNtupleDColumn(fStepsNtuple, "x_nm");
  analysis->CreateNtupleDColumn(fStepsNtuple, "y_nm");
  analysis->FinishNtuple(fStepsNtuple);
  const auto summary = analysis->CreateNtuple("run", "run metadata");
  analysis->CreateNtupleSColumn(summary, "name");
  analysis->CreateNtupleSColumn(summary, "particle");
  analysis->CreateNtupleDColumn(summary, "energy_MeV");
  analysis->CreateNtupleDColumn(summary, "events");
  analysis->CreateNtupleSColumn(summary, "physics_list");
  analysis->FinishNtuple(summary);
  const auto outcomes = analysis->CreateNtuple("outcomes", "primary particle outcomes");
  analysis->CreateNtupleIColumn(outcomes, "event");
  analysis->CreateNtupleSColumn(outcomes, "outcome");
  analysis->CreateNtupleDColumn(outcomes, "final_energy_MeV");
  analysis->CreateNtupleDColumn(outcomes, "x_nm");
  analysis->CreateNtupleDColumn(outcomes, "y_nm");
  analysis->CreateNtupleDColumn(outcomes, "depth_nm");
  analysis->FinishNtuple(outcomes);
  fLayerSummaryNtuple = analysis->CreateNtuple("layer_summary", "exact run-level layer scores");
  analysis->CreateNtupleIColumn(fLayerSummaryNtuple, "layer");
  analysis->CreateNtupleSColumn(fLayerSummaryNtuple, "layer_name");
  analysis->CreateNtupleDColumn(fLayerSummaryNtuple, "edep_MeV");
  analysis->CreateNtupleDColumn(fLayerSummaryNtuple, "niel_diagnostic_MeV");
  analysis->CreateNtupleDColumn(fLayerSummaryNtuple, "niel_transport_MeV");
  analysis->CreateNtupleDColumn(fLayerSummaryNtuple, "edep_ionizing_MeV");
  analysis->CreateNtupleDColumn(fLayerSummaryNtuple, "steps");
  analysis->FinishNtuple(fLayerSummaryNtuple);
  fDepthProfileNtuple = analysis->CreateNtuple("depth_profile", "exact run-level depth scores");
  analysis->CreateNtupleIColumn(fDepthProfileNtuple, "layer");
  analysis->CreateNtupleSColumn(fDepthProfileNtuple, "layer_name");
  analysis->CreateNtupleDColumn(fDepthProfileNtuple, "depth_nm");
  analysis->CreateNtupleDColumn(fDepthProfileNtuple, "edep_MeV");
  analysis->CreateNtupleDColumn(fDepthProfileNtuple, "niel_diagnostic_MeV");
  analysis->CreateNtupleDColumn(fDepthProfileNtuple, "niel_transport_MeV");
  analysis->CreateNtupleDColumn(fDepthProfileNtuple, "edep_ionizing_MeV");
  analysis->CreateNtupleDColumn(fDepthProfileNtuple, "steps");
  analysis->FinishNtuple(fDepthProfileNtuple);
}

void RunAction::EndOfRunAction(const G4Run* run) {
  auto* analysis = G4AnalysisManager::Instance();
  if (run && !G4Threading::IsWorkerThread()) {
    const auto id = 1;
    analysis->FillNtupleSColumn(id, 0, fConfig.name);
    analysis->FillNtupleSColumn(id, 1, fConfig.particle);
    analysis->FillNtupleDColumn(id, 2, fConfig.energy_MeV);
    analysis->FillNtupleDColumn(id, 3, run->GetNumberOfEvent());
    analysis->FillNtupleSColumn(id, 4, fConfig.physics_list);
    analysis->AddNtupleRow(id);
    const auto* scored = dynamic_cast<const RadiationRun*>(run);
    if (scored) {
      for (std::size_t layer = 0; layer < fConfig.layers.size(); ++layer) {
        const auto& value = scored->Layer(layer);
        analysis->FillNtupleIColumn(fLayerSummaryNtuple, 0, static_cast<int>(layer));
        analysis->FillNtupleSColumn(fLayerSummaryNtuple, 1, fConfig.layers[layer].name);
        analysis->FillNtupleDColumn(fLayerSummaryNtuple, 2, value.edep_MeV);
        analysis->FillNtupleDColumn(fLayerSummaryNtuple, 3, value.niel_diagnostic_MeV);
        analysis->FillNtupleDColumn(fLayerSummaryNtuple, 4, value.niel_transport_MeV);
        analysis->FillNtupleDColumn(fLayerSummaryNtuple, 5, value.edep_ionizing_MeV);
        analysis->FillNtupleDColumn(fLayerSummaryNtuple, 6, static_cast<double>(value.steps));
        analysis->AddNtupleRow(fLayerSummaryNtuple);
        const auto thickness = fConfig.layers[layer].thickness_nm;
        for (int bin = 0; bin < scored->DepthBins(); ++bin) {
          const auto& depth = scored->Depth(layer, bin);
          analysis->FillNtupleIColumn(fDepthProfileNtuple, 0, static_cast<int>(layer));
          analysis->FillNtupleSColumn(fDepthProfileNtuple, 1, fConfig.layers[layer].name);
          analysis->FillNtupleDColumn(fDepthProfileNtuple, 2,
                                      thickness * (static_cast<double>(bin) + 0.5) / scored->DepthBins());
          analysis->FillNtupleDColumn(fDepthProfileNtuple, 3, depth.edep_MeV);
          analysis->FillNtupleDColumn(fDepthProfileNtuple, 4, depth.niel_diagnostic_MeV);
          analysis->FillNtupleDColumn(fDepthProfileNtuple, 5, depth.niel_transport_MeV);
          analysis->FillNtupleDColumn(fDepthProfileNtuple, 6, depth.edep_ionizing_MeV);
          analysis->FillNtupleDColumn(fDepthProfileNtuple, 7, static_cast<double>(depth.steps));
          analysis->AddNtupleRow(fDepthProfileNtuple);
        }
      }
    }
  }
  analysis->Write();
  analysis->CloseFile();
  G4cout << "Completed " << fConfig.name << " with "
         << (run ? run->GetNumberOfEvent() : 0) << " events" << G4endl;
}
