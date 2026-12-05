#include "SimulationConfig.hh"
#include <fstream>
#include <stdexcept>
#include <cmath>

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

MaterialSpec MaterialFromJson(const std::string& id, const nlohmann::json& item) {
  MaterialSpec spec;
  spec.id = id;
  spec.density_g_cm3 = item.at("density_g_cm3").get<double>();
  spec.atoms = item.at("atoms").get<std::map<std::string, double>>();
  spec.source = item.value("source", "unspecified");
  if (spec.density_g_cm3 <= 0.0 || spec.atoms.empty())
    throw std::runtime_error("Invalid material snapshot: " + id);
  for (const auto& [symbol, count] : spec.atoms)
    if (count <= 0.0) throw std::runtime_error("Invalid atom count for " + symbol + " in " + id);
  return spec;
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
  // A material snapshot makes a user-created experiment reproducible even if
  // the local material library is edited after the simulation has finished.
  if (root.contains("material_overrides")) {
    for (const auto& [id, item] : root.at("material_overrides").items())
      config.materials[id] = MaterialFromJson(id, item);
  }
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
    config.custom_ion = config.particle == "ion";
    if (config.custom_ion) {
      config.ion_Z = p.at("Z").get<int>();
      config.ion_A = p.at("A").get<int>();
      config.ion_charge_e = p.value("charge_e", config.ion_Z);
      config.ion_excitation_MeV = p.value("excitation_MeV", 0.0);
    }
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
  config.diagnostic_niel = root.value("diagnostic_niel", config.diagnostic_niel);
  config.displacement_mode = root.value("displacement_mode", config.displacement_mode);
  config.recoil_recording = root.value("recoil_recording", config.recoil_recording);
  config.study_scope = root.value("study_scope", config.study_scope);
  config.environment_mode = root.value("environment_mode", config.environment_mode);
  config.angular_distribution = root.value("angular_distribution", config.angular_distribution);
  config.damage_model = root.value("damage_model", config.damage_model);
  config.silicon_niel_mode = root.value("silicon_niel_mode", "disabled");
  config.silicon_hadronic_reference_path = root.value(
      "silicon_hadronic_reference_path", "data/reference/srniel_si_proton_hadronic_20260512.json");
  config.metadata = root.value("metadata", nlohmann::json::object());
  if (config.layers.empty()) throw std::runtime_error("Run config has no layers");
  if (config.materials.empty()) throw std::runtime_error("Run config has no materials");
  for (const auto& layer : config.layers)
    if (!config.materials.count(layer.material))
      throw std::runtime_error("Unknown material in layer: " + layer.material);
  if (config.angular_distribution != "normal" && config.angular_distribution != "cosine_front_hemisphere")
    throw std::runtime_error("Unknown angular_distribution: " + config.angular_distribution);
  if (config.damage_model != "transport_only" && config.damage_model != "nrt_displacement_estimate")
    throw std::runtime_error("Unknown damage_model: " + config.damage_model);
  if (config.damage_model == "nrt_displacement_estimate") config.recoil_recording = true;
  if (config.particle != "proton" && config.particle != "electron" && config.particle != "ion")
    throw std::runtime_error("Unsupported particle: " + config.particle);
  if (config.silicon_niel_mode != "disabled" && config.silicon_niel_mode != "si_proton_hybrid_v1")
    throw std::runtime_error("Unknown silicon_niel_mode: " + config.silicon_niel_mode);
  if (config.silicon_niel_mode == "si_proton_hybrid_v1") {
    if (config.study_scope != "silicon_control")
      throw std::runtime_error("si_proton_hybrid_v1 requires study_scope=silicon_control");
    if (config.particle != "proton" || config.energy_MeV < 0.05 || config.energy_MeV > 10.)
      throw std::runtime_error("si_proton_hybrid_v1 requires protons with initial energy in [0.05, 10] MeV");
    for (const auto& layer : config.layers) {
      const auto& material = config.materials.at(layer.material);
      const auto& atoms = material.atoms;
      if (atoms.size() != 1 || atoms.count("Si") != 1 ||
          !std::isfinite(atoms.at("Si")) || atoms.at("Si") <= 0.)
        throw std::runtime_error("si_proton_hybrid_v1 is restricted to pure silicon layers");
      if (!std::isfinite(material.density_g_cm3) || material.density_g_cm3 <= 0. ||
          !std::isfinite(layer.thickness_nm) || layer.thickness_nm <= 0.)
        throw std::runtime_error("si_proton_hybrid_v1 requires positive finite silicon density and thickness");
    }
    std::ifstream reference(config.silicon_hadronic_reference_path);
    if (!reference) throw std::runtime_error("Cannot open silicon hadronic reference table");
    reference >> config.silicon_hadronic_reference;
    const auto& ref = config.silicon_hadronic_reference;
    if (ref.value("schema_version", 0) != 1 || ref.value("particle", "") != "proton" ||
        ref.value("material", "") != "Si" || ref.value("displacement_threshold_eV", 0.) != 21. ||
        ref.value("generator", "") != "SR-NIEL-7 version 11.1, 12 May 2026; hadronic no scaling" ||
        !ref.contains("grid") || !ref["grid"].is_array() || ref["grid"].size() < 2)
      throw std::runtime_error("Invalid silicon hadronic reference metadata");
    double last_energy = 0.;
    for (const auto& row : ref["grid"]) {
      const double e = row.at("energy_MeV").get<double>();
      const double h = row.at("hadronic_difference_MeV_cm2_g").get<double>();
      const double total = row.at("srniel_total_MeV_cm2_g").get<double>();
      const double coulomb = row.at("srniel_coulomb_MeV_cm2_g").get<double>();
      if (!std::isfinite(e) || !std::isfinite(h) || !std::isfinite(total) ||
          !std::isfinite(coulomb) || e <= last_energy || h < 0. ||
          std::abs((total-coulomb)-h) > 1e-11)
        throw std::runtime_error("Invalid or unsorted silicon hadronic reference grid");
      last_energy = e;
    }
    if (ref["grid"].front().at("energy_MeV").get<double>() > 0.05 || last_energy < 10.)
      throw std::runtime_error("Silicon hadronic reference does not cover [0.05, 10] MeV");
  }
  if (config.energy_MeV <= 0.0) throw std::runtime_error("Particle energy must be positive");
  if (config.custom_ion && (config.ion_Z < 1 || config.ion_Z > 92 ||
                            config.ion_A < config.ion_Z || config.ion_charge_e < 0 ||
                            config.ion_charge_e > config.ion_Z || config.ion_excitation_MeV < 0.0))
    throw std::runtime_error("Invalid custom ion: require 1<=Z<=92, A>=Z, 0<=charge<=Z");
  return config;
}
