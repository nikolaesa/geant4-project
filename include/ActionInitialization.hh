#pragma once

#include "G4VUserActionInitialization.hh"
#include "SimulationConfig.hh"

class DetectorConstruction;

class ActionInitialization final : public G4VUserActionInitialization {
public:
  ActionInitialization(const DetectorConstruction* detector,
                       SimulationConfig config);
  void Build() const override;
  void BuildForMaster() const override;

private:
  const DetectorConstruction* fDetector;
  SimulationConfig fConfig;
};
