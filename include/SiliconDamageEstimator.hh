#pragma once

#include "SimulationConfig.hh"
#include <vector>

// Track-length estimator for the opt-in Si/proton study. The Coulomb part
// integrates a Geant4 screened cross section with a Lindhard partition; the
// hadronic part is a separately sourced SR-NIEL response. It DOES NOT alter
// Geant4 transport or represent observed deposited energy.
class SiliconDamageEstimator {
public:
  explicit SiliconDamageEstimator(const SimulationConfig& config);
  // Returns false outside the documented energy domain; never extrapolates.
  bool Evaluate(double energy_MeV, double& coulomb_MeV_cm2_g,
                double& hadronic_MeV_cm2_g) const;

private:
  std::vector<double> fEnergy, fCoulomb, fHadronEnergy, fHadron;
};
