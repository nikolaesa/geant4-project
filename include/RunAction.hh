#pragma once

#include "SimulationConfig.hh"
#include "G4UserRunAction.hh"

class G4Run;

class RunAction final : public G4UserRunAction {
public:
  explicit RunAction(const SimulationConfig& config);
  G4Run* GenerateRun() override;
  void BeginOfRunAction(const G4Run*) override;
  void EndOfRunAction(const G4Run*) override;

private:
  SimulationConfig fConfig;
  int fStepsNtuple = -1;
  int fLayerSummaryNtuple = -1;
  int fDepthProfileNtuple = -1;
  int fRecoilNtuple = -1;
  int fSiliconNtuple = -1;
  int fSiliconDepthNtuple = -1;
};
