#pragma once

#include "SimulationConfig.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include <memory>

class G4ParticleGun;
class G4Event;

class PrimaryGeneratorAction final : public G4VUserPrimaryGeneratorAction {
public:
  explicit PrimaryGeneratorAction(const SimulationConfig& config);
  ~PrimaryGeneratorAction() override;
  void GeneratePrimaries(G4Event*) override;

private:
  std::unique_ptr<G4ParticleGun> fGun;
  SimulationConfig fConfig;
};
