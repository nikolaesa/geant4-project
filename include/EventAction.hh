#pragma once

#include "G4UserEventAction.hh"
#include "G4ThreeVector.hh"
#include "globals.hh"
#include "RadiationRun.hh"

#include <cstddef>
#include <vector>

class G4Event;

class EventAction final : public G4UserEventAction {
public:
  explicit EventAction(std::size_t layer_count);
  void BeginOfEventAction(const G4Event*) override;
  void EndOfEventAction(const G4Event*) override;
  void RecordPrimaryOutcome(const G4String& outcome, const G4ThreeVector& position,
                            G4double energy, G4double depthNm);
  void RecordStep(int layer, G4double edep, G4double niel_diagnostic,
                  G4double niel_transport, G4double edep_ionizing,
                  G4bool primary, G4double si_coulomb, G4double si_hadronic);
  void RecordPrimaryTransportStep(int layer, G4double step_length,
                                  G4double pre_kinetic, G4double post_kinetic,
                                  G4double depth_nm);
  void RecordEscapedKineticEnergy(G4double kinetic_energy);

private:
  G4int fEventId = -1;
  G4bool fRecorded = false;
  G4String fOutcome = "не классифицирован";
  G4ThreeVector fPosition;
  G4double fEnergy = 0.;
  G4double fDepthNm = 0.;
  std::vector<RadiationScore> fLayerScores;
  G4double fPrimaryPathNm = 0.;
  G4double fPrimaryKineticLoss = 0.;
  G4double fPrimaryMaxDepthNm = 0.;
  G4int fPrimaryTerminalLayer = -1;
  G4double fEscapedKineticEnergy = 0.;
};
