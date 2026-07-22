#include "ActionInitialization.hh"
#include "DetectorConstruction.hh"
#include "ProgressReporter.hh"
#include "SimulationConfig.hh"
#include "G4MTRunManager.hh"
#include "G4PhysListFactory.hh"
#include "G4ProductionCutsTable.hh"
#include "G4RunManagerFactory.hh"
#include "G4StepLimiterPhysics.hh"
#include "G4SystemOfUnits.hh"
#include "G4UImanager.hh"
#include "G4Version.hh"
#include "G4ios.hh"
#include "Randomize.hh"
#include <filesystem>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>

namespace {
void Usage() {
  std::cerr << "Usage: perovskite-sim --config RUN.json --output DIR "
               "[--threads N] [--seed UINT64]\n";
}
}

int main(int argc, char** argv) {
  try {
    std::string configPath;
    std::string output = "results/run";
    int threads = 1;
    unsigned long long seed = 12345;
    for (int i = 1; i < argc; ++i) {
      const std::string arg(argv[i]);
      if (arg == "--config" && i + 1 < argc) configPath = argv[++i];
      else if (arg == "--output" && i + 1 < argc) output = argv[++i];
      else if (arg == "--threads" && i + 1 < argc) threads = std::stoi(argv[++i]);
      else if (arg == "--seed" && i + 1 < argc) seed = std::stoull(argv[++i]);
      else { Usage(); return 2; }
    }
    if (configPath.empty()) { Usage(); return 2; }
    auto config = SimulationConfig::Load(configPath);
    const auto outputPath = std::filesystem::absolute(output);
    std::filesystem::create_directories(outputPath);
    std::filesystem::current_path(outputPath);
    ProgressReporter::Configure("progress.json", config.events);
    G4Random::setTheSeed(static_cast<long>(seed));

    auto type = threads > 1 ? G4RunManagerType::MT : G4RunManagerType::Serial;
    auto* runManager = G4RunManagerFactory::CreateRunManager(type);
    if (auto* mt = dynamic_cast<G4MTRunManager*>(runManager))
      mt->SetNumberOfThreads(threads);
    auto* detector = new DetectorConstruction(config);
    runManager->SetUserInitialization(detector);
    G4ProductionCutsTable::GetProductionCutsTable()->SetEnergyRange(100. * eV, 100. * TeV);
    G4PhysListFactory factory;
    auto* physics = factory.GetReferencePhysList(config.physics_list);
    if (!physics) throw std::runtime_error("Unknown physics list: " + config.physics_list);
    physics->RegisterPhysics(new G4StepLimiterPhysics);
    runManager->SetUserInitialization(physics);
    runManager->SetUserInitialization(new ActionInitialization(detector, config));
    runManager->Initialize();
    auto* ui = G4UImanager::GetUIpointer();
    ui->ApplyCommand("/run/beamOn " + std::to_string(config.events));
    nlohmann::json manifest = {
      {"name", config.name}, {"config", configPath}, {"output", output},
      {"particle", config.particle}, {"energy_MeV", config.energy_MeV},
      {"events", config.events}, {"threads", threads}, {"seed", seed},
      {"physics_list", config.physics_list}, {"production_cut_nm", config.production_cut_nm},
      {"max_step_nm", config.max_step_nm}, {"metadata", config.metadata},
      {"niel_definition", "diagnostic: G4NIELCalculator with G4ICRU49NuclearStoppingModel; transport: G4Step::GetNonIonizingEnergyDeposit; neither is PCE calibration"},
      {"geant4_version", G4Version},
      {"data_environment", {
        {"G4PARTICLEHPDATA", std::getenv("G4PARTICLEHPDATA") ? std::getenv("G4PARTICLEHPDATA") : ""},
        {"G4PROTONHPDATA", std::getenv("G4PROTONHPDATA") ? std::getenv("G4PROTONHPDATA") : ""},
        {"G4NEUTRONHPDATA", std::getenv("G4NEUTRONHPDATA") ? std::getenv("G4NEUTRONHPDATA") : ""},
        {"G4LEDATA", std::getenv("G4LEDATA") ? std::getenv("G4LEDATA") : ""},
        {"G4PARTICLEXSDATA", std::getenv("G4PARTICLEXSDATA") ? std::getenv("G4PARTICLEXSDATA") : ""}
      }},
      {"layers", nlohmann::json::array()}
    };
    for (const auto& layer : config.layers)
      manifest["layers"].push_back({{"name", layer.name}, {"material", layer.material}, {"thickness_nm", layer.thickness_nm}, {"density_g_cm3", config.materials.at(layer.material).density_g_cm3}});
    std::ofstream manifestFile("manifest.json");
    manifestFile << manifest.dump(2) << '\n';
    delete runManager;
    return 0;
  } catch (const std::exception& error) {
    G4cerr << "Fatal configuration/runtime error: " << error.what() << G4endl;
    return 1;
  }
}
