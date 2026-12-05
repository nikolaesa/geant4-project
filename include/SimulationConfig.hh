#pragma once

#include <map>
#include <string>
#include <vector>
#include <nlohmann/json.hpp>

struct MaterialSpec {
  std::string id;
  double density_g_cm3{};
  std::map<std::string, double> atoms;
  std::string source;
};

struct LayerSpec {
  std::string name;
  std::string material;
  double thickness_nm{};
};

struct SimulationConfig {
  std::string name = "perovskite_run";
  std::string materials_file;
  std::string device_file;
  std::string device_id;
  std::vector<LayerSpec> layers;
  std::map<std::string, MaterialSpec> materials;
  std::string particle = "proton";
  // ``ion`` is deliberately an explicit mode instead of an arbitrary particle
  // name.  It lets the interface preserve Z/A/charge in run.json and stops a
  // typo from silently becoming a different Geant4 particle.
  bool custom_ion = false;
  int ion_Z = 0;
  int ion_A = 0;
  int ion_charge_e = 0;
  double ion_excitation_MeV = 0.0;
  double energy_MeV = 1.0;
  double direction_x = 0.0;
  double direction_y = 0.0;
  double direction_z = 1.0;
  long long events = 1000;
  // -1 retains every transport step (CLI/benchmark compatibility).  The local
  // UI sets this to one event and receives exact aggregate scorers separately.
  long long track_sample_events = -1;
  // For a thick passive layer the UI can use a step matched to its 100-bin
  // profile. Thin active layers always retain max_step_nm.
  bool adaptive_step_by_depth_bin = false;
  std::string physics_list = "QGSP_BIC_AllHP";
  double production_cut_nm = 1.0;
  double max_step_nm = 1.0;
  int depth_bins = 100;
  // Range/stopping controls do not need a costly G4NIELCalculator evaluation
  // at every step. Device and damage runs keep this true by default.
  bool diagnostic_niel = true;
  bool displacement_mode = false;
  bool recoil_recording = false;
  std::string study_scope = "perovskite_material";
  std::string environment_mode = "van_allen_energy_grid";
  std::string angular_distribution = "normal";
  std::string damage_model = "transport_only";
  // Opt-in research estimator. Never changes or reinterprets legacy scores.
  std::string silicon_niel_mode = "disabled";
  std::string silicon_hadronic_reference_path;
  nlohmann::json silicon_hadronic_reference = nlohmann::json::object();
  nlohmann::json metadata = nlohmann::json::object();

  static SimulationConfig Load(const std::string& path);
};
