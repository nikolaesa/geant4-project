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
  bool displacement_mode = false;
  nlohmann::json metadata = nlohmann::json::object();

  static SimulationConfig Load(const std::string& path);
};
