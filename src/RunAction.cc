#include "RunAction.hh"
#include "RadiationRun.hh"
#include "G4AnalysisManager.hh"
#include "G4Run.hh"
#include "G4SystemOfUnits.hh"
#include "G4Threading.hh"
#include "G4ios.hh"
#include <filesystem>
#include <cmath>

namespace {
double StandardError(double sum, double squared_sum, long long events) {
  if (events < 2) return 0.;
  const auto n = static_cast<double>(events);
  const auto numerator = squared_sum - sum * sum / n;
  const auto sample_variance = std::max(0., numerator / (n - 1.));
  return std::sqrt(sample_variance / n);
}
}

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
  analysis->CreateNtupleDColumn(outcomes, "primary_path_nm");
  analysis->CreateNtupleDColumn(outcomes, "primary_kinetic_loss_MeV");
  analysis->CreateNtupleDColumn(outcomes, "primary_max_depth_nm");
  analysis->CreateNtupleIColumn(outcomes, "terminal_layer");
  analysis->CreateNtupleDColumn(outcomes, "escaped_kinetic_energy_MeV");
  analysis->FinishNtuple(outcomes);
  fLayerSummaryNtuple = analysis->CreateNtuple("layer_summary", "exact run-level layer scores");
  analysis->CreateNtupleIColumn(fLayerSummaryNtuple, "layer");
  analysis->CreateNtupleSColumn(fLayerSummaryNtuple, "layer_name");
  analysis->CreateNtupleDColumn(fLayerSummaryNtuple, "edep_MeV");
  analysis->CreateNtupleDColumn(fLayerSummaryNtuple, "niel_diagnostic_MeV");
  analysis->CreateNtupleDColumn(fLayerSummaryNtuple, "niel_transport_MeV");
  analysis->CreateNtupleDColumn(fLayerSummaryNtuple, "edep_ionizing_MeV");
  analysis->CreateNtupleDColumn(fLayerSummaryNtuple, "steps");
  analysis->CreateNtupleDColumn(fLayerSummaryNtuple, "primary_niel_diagnostic_MeV");
  analysis->CreateNtupleDColumn(fLayerSummaryNtuple, "primary_niel_transport_MeV");
  analysis->CreateNtupleDColumn(fLayerSummaryNtuple, "events");
  analysis->CreateNtupleDColumn(fLayerSummaryNtuple, "edep_standard_error_MeV");
  analysis->CreateNtupleDColumn(fLayerSummaryNtuple, "niel_diagnostic_standard_error_MeV");
  analysis->CreateNtupleDColumn(fLayerSummaryNtuple, "niel_transport_standard_error_MeV");
  analysis->CreateNtupleDColumn(fLayerSummaryNtuple, "edep_ionizing_standard_error_MeV");
  analysis->CreateNtupleDColumn(fLayerSummaryNtuple, "primary_niel_diagnostic_standard_error_MeV");
  analysis->CreateNtupleDColumn(fLayerSummaryNtuple, "primary_niel_transport_standard_error_MeV");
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
  analysis->CreateNtupleDColumn(fDepthProfileNtuple, "primary_niel_diagnostic_MeV");
  analysis->CreateNtupleDColumn(fDepthProfileNtuple, "primary_niel_transport_MeV");
  analysis->FinishNtuple(fDepthProfileNtuple);
  fRecoilNtuple = analysis->CreateNtuple("recoils", "primary knock-on atom candidates");
  analysis->CreateNtupleIColumn(fRecoilNtuple, "event");
  analysis->CreateNtupleIColumn(fRecoilNtuple, "parent_track");
  analysis->CreateNtupleIColumn(fRecoilNtuple, "layer");
  analysis->CreateNtupleSColumn(fRecoilNtuple, "layer_name");
  analysis->CreateNtupleSColumn(fRecoilNtuple, "particle");
  analysis->CreateNtupleIColumn(fRecoilNtuple, "Z");
  analysis->CreateNtupleIColumn(fRecoilNtuple, "A");
  analysis->CreateNtupleDColumn(fRecoilNtuple, "kinetic_MeV");
  analysis->CreateNtupleDColumn(fRecoilNtuple, "cascade_energy_MeV");
  analysis->CreateNtupleDColumn(fRecoilNtuple, "depth_nm");
  analysis->CreateNtupleSColumn(fRecoilNtuple, "creator_process");
  analysis->FinishNtuple(fRecoilNtuple);
  if (fConfig.silicon_niel_mode == "si_proton_hybrid_v1") {
    fSiliconNtuple = analysis->CreateNtuple("silicon_niel", "Si research track-length estimator; not deposited energy");
    analysis->CreateNtupleIColumn(fSiliconNtuple, "layer");
    analysis->CreateNtupleSColumn(fSiliconNtuple, "layer_name");
    analysis->CreateNtupleDColumn(fSiliconNtuple, "coulomb_MeV_sum");
    analysis->CreateNtupleDColumn(fSiliconNtuple, "hadronic_reference_MeV_sum");
    analysis->CreateNtupleDColumn(fSiliconNtuple, "combined_MeV_sum");
    analysis->CreateNtupleDColumn(fSiliconNtuple, "unsupported_primary_path_nm");
    analysis->CreateNtupleDColumn(fSiliconNtuple, "events");
    analysis->CreateNtupleDColumn(fSiliconNtuple, "coulomb_mean_standard_error_MeV");
    analysis->CreateNtupleDColumn(fSiliconNtuple, "hadronic_mean_standard_error_MeV");
    analysis->CreateNtupleDColumn(fSiliconNtuple, "combined_mean_standard_error_MeV");
    analysis->FinishNtuple(fSiliconNtuple);
    fSiliconDepthNtuple = analysis->CreateNtuple("silicon_niel_depth", "Si estimator by depth; not deposited energy");
    analysis->CreateNtupleIColumn(fSiliconDepthNtuple, "layer");
    analysis->CreateNtupleSColumn(fSiliconDepthNtuple, "layer_name");
    analysis->CreateNtupleDColumn(fSiliconDepthNtuple, "depth_nm");
    analysis->CreateNtupleDColumn(fSiliconDepthNtuple, "coulomb_MeV_sum");
    analysis->CreateNtupleDColumn(fSiliconDepthNtuple, "hadronic_reference_MeV_sum");
    analysis->CreateNtupleDColumn(fSiliconDepthNtuple, "unsupported_primary_path_nm");
    analysis->FinishNtuple(fSiliconDepthNtuple);
  }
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
        analysis->FillNtupleDColumn(fLayerSummaryNtuple, 7, value.primary_niel_diagnostic_MeV);
        analysis->FillNtupleDColumn(fLayerSummaryNtuple, 8, value.primary_niel_transport_MeV);
        analysis->FillNtupleDColumn(fLayerSummaryNtuple, 9, static_cast<double>(value.events));
        analysis->FillNtupleDColumn(fLayerSummaryNtuple, 10,
                                    StandardError(value.edep_MeV, value.edep_squared_MeV2, value.events));
        analysis->FillNtupleDColumn(fLayerSummaryNtuple, 11,
                                    StandardError(value.niel_diagnostic_MeV, value.niel_diagnostic_squared_MeV2, value.events));
        analysis->FillNtupleDColumn(fLayerSummaryNtuple, 12,
                                    StandardError(value.niel_transport_MeV, value.niel_transport_squared_MeV2, value.events));
        analysis->FillNtupleDColumn(fLayerSummaryNtuple, 13,
                                    StandardError(value.edep_ionizing_MeV, value.edep_ionizing_squared_MeV2, value.events));
        analysis->FillNtupleDColumn(fLayerSummaryNtuple, 14,
                                    StandardError(value.primary_niel_diagnostic_MeV, value.primary_niel_diagnostic_squared_MeV2, value.events));
        analysis->FillNtupleDColumn(fLayerSummaryNtuple, 15,
                                    StandardError(value.primary_niel_transport_MeV, value.primary_niel_transport_squared_MeV2, value.events));
        analysis->AddNtupleRow(fLayerSummaryNtuple);
        if (fSiliconNtuple >= 0) {
          const double combined = value.si_coulomb_MeV + value.si_hadronic_MeV;
          analysis->FillNtupleIColumn(fSiliconNtuple, 0, static_cast<int>(layer));
          analysis->FillNtupleSColumn(fSiliconNtuple, 1, fConfig.layers[layer].name);
          analysis->FillNtupleDColumn(fSiliconNtuple, 2, value.si_coulomb_MeV);
          analysis->FillNtupleDColumn(fSiliconNtuple, 3, value.si_hadronic_MeV);
          analysis->FillNtupleDColumn(fSiliconNtuple, 4, combined);
          analysis->FillNtupleDColumn(fSiliconNtuple, 5, value.si_unsupported_path_nm);
          analysis->FillNtupleDColumn(fSiliconNtuple, 6, static_cast<double>(value.events));
          analysis->FillNtupleDColumn(fSiliconNtuple, 7, StandardError(value.si_coulomb_MeV, value.si_coulomb_squared_MeV2, value.events));
          analysis->FillNtupleDColumn(fSiliconNtuple, 8, StandardError(value.si_hadronic_MeV, value.si_hadronic_squared_MeV2, value.events));
          analysis->FillNtupleDColumn(fSiliconNtuple, 9, StandardError(combined, value.si_combined_squared_MeV2, value.events));
          analysis->AddNtupleRow(fSiliconNtuple);
        }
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
          analysis->FillNtupleDColumn(fDepthProfileNtuple, 8, depth.primary_niel_diagnostic_MeV);
          analysis->FillNtupleDColumn(fDepthProfileNtuple, 9, depth.primary_niel_transport_MeV);
          analysis->AddNtupleRow(fDepthProfileNtuple);
          if (fSiliconDepthNtuple >= 0) {
            analysis->FillNtupleIColumn(fSiliconDepthNtuple, 0, static_cast<int>(layer));
            analysis->FillNtupleSColumn(fSiliconDepthNtuple, 1, fConfig.layers[layer].name);
            analysis->FillNtupleDColumn(fSiliconDepthNtuple, 2, thickness*(static_cast<double>(bin)+.5)/scored->DepthBins());
            analysis->FillNtupleDColumn(fSiliconDepthNtuple, 3, depth.si_coulomb_MeV);
            analysis->FillNtupleDColumn(fSiliconDepthNtuple, 4, depth.si_hadronic_MeV);
            analysis->FillNtupleDColumn(fSiliconDepthNtuple, 5, depth.si_unsupported_path_nm);
            analysis->AddNtupleRow(fSiliconDepthNtuple);
          }
        }
      }
    }
  }
  analysis->Write();
  analysis->CloseFile();
  G4cout << "Completed " << fConfig.name << " with "
         << (run ? run->GetNumberOfEvent() : 0) << " events" << G4endl;
}
