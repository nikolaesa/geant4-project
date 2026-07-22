#include "SimulationConfig.hh"
#include <fstream>
#include <stdexcept>

namespace {
std::string ResolvePath(const std::string& path) { return path; }

std::map<std::string, MaterialSpec> LoadMaterials(const std::string& path) {
  std::ifstream input(ResolvePath(path));
  if (!input) throw std::runtime_error("Cannot open materials file: " + path);
  nlohmann::json root; input >> root;
  std::map<std::string, MaterialSpec> result;
  for (const auto& [id, item] : root.at("materials").items()) {
    MaterialSpec spec;
    spec.id = id;
    spec.density_g_cm3 = item.at("density_g_cm3").get<double>();
    spec.atoms = item.at("atoms").get<std::map<std::string, double>>();
    spec.source = item.value("source", "unspecified");
    result.emplace(id, std::move(spec));
  }
  return result;
}

std::vector<LayerSpec> LoadDevice(const std::string& path,
                                  const std::string& id) {
  std::ifstream input(ResolvePath(path));
  if (!input) throw std::runtime_error("Cannot open device file: " + path);
  nlohmann::json root; input >> root;
  const auto& device = root.at("devices").at(id);
  std::vector<LayerSpec> layers;
  for (const auto& item : device.at("layers")) {
    layers.push_back({item.at("name").get<std::string>(),
                      item.at("material").get<std::string>(),
                      item.at("thickness_nm").get<double>()});
  }
  return layers;
}
}

SimulationConfig SimulationConfig::Load(const std::string& path) {
  std::ifstream input(path);
  if (!input) throw std::runtime_error("Cannot open run config: " + path);
  nlohmann::json root; input >> root;
  SimulationConfig config;
  config.name = root.value("name", config.name);
  config.materials_file = root.value("materials_file", "");
  config.device_file = root.value("device_file", "");
  config.device_id = root.value("device_id", "");
  if (!config.materials_file.empty()) config.materials = LoadMaterials(config.materials_file);
  if (!config.device_file.empty() && !config.device_id.empty())
    config.layers = LoadDevice(config.device_file, config.device_id);
  if (root.contains("layers")) {
    config.layers.clear();
    for (const auto& item : root.at("layers"))
      config.layers.push_back({item.at("name"), item.at("material"), item.at("thickness_nm")});
  }
  if (root.contains("particle")) {
    const auto& p = root.at("particle");
    config.particle = p.value("name", config.particle);
    config.energy_MeV = p.value("energy_MeV", config.energy_MeV);
    if (p.contains("direction")) {
      config.direction_x = p.at("direction").at(0);
      config.direction_y = p.at("direction").at(1);
      config.direction_z = p.at("direction").at(2);
    }
  }
  config.events = root.value("events", config.events);
  config.track_sample_events = root.value("track_sample_events", config.track_sample_events);
  config.adaptive_step_by_depth_bin = root.value("adaptive_step_by_depth_bin", config.adaptive_step_by_depth_bin);
  config.physics_list = root.value("physics_list", config.physics_list);
  config.production_cut_nm = root.value("production_cut_nm", config.production_cut_nm);
  config.max_step_nm = root.value("max_step_nm", config.max_step_nm);
  config.depth_bins = root.value("depth_bins", config.depth_bins);
  config.displacement_mode = root.value("displacement_mode", config.displacement_mode);
  config.metadata = root.value("metadata", nlohmann::json::object());
  if (config.layers.empty()) throw std::runtime_error("Run config has no layers");
  if (config.materials.empty()) throw std::runtime_error("Run config has no materials");
  for (const auto& layer : config.layers)
    if (!config.materials.count(layer.material))
      throw std::runtime_error("Unknown material in layer: " + layer.material);
  return config;
}
