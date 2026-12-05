#include "ActionInitialization.hh"
#include "DetectorConstruction.hh"
#include "EventAction.hh"
#include "PrimaryGeneratorAction.hh"
#include "RunAction.hh"
#include "SteppingAction.hh"

ActionInitialization::ActionInitialization(const DetectorConstruction* detector,
                                           SimulationConfig config)
    : fDetector(detector), fConfig(std::move(config)) {}

void ActionInitialization::Build() const {
  SetUserAction(new PrimaryGeneratorAction(fConfig));
  SetUserAction(new RunAction(fConfig));
  auto* eventAction = new EventAction(fConfig.layers.size());
  SetUserAction(eventAction);
  SetUserAction(new SteppingAction(fDetector,
                                   fConfig.diagnostic_niel && fConfig.particle != "electron",
                                   eventAction));
}

void ActionInitialization::BuildForMaster() const { SetUserAction(new RunAction(fConfig)); }
