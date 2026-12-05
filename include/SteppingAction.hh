#pragma once

#include "G4UserSteppingAction.hh"

class DetectorConstruction;
class EventAction;
class G4NIELCalculator;
class SiliconDamageEstimator;
class G4Step;

class SteppingAction final : public G4UserSteppingAction {
public:
  SteppingAction(const DetectorConstruction* detector, bool diagnostic_niel,
                 EventAction* eventAction);
  ~SteppingAction() override;
  void UserSteppingAction(const G4Step*) override;

private:
  const DetectorConstruction* fDetector;
  G4NIELCalculator* fNIEL;
  SiliconDamageEstimator* fSiliconDamage = nullptr;
  bool fDiagnosticNIEL;
  EventAction* fEventAction;
};
