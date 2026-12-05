#pragma once

#include "G4Run.hh"

#include <cstddef>
#include <vector>

struct RadiationScore {
  double edep_MeV = 0.;
  double niel_diagnostic_MeV = 0.;
  double niel_transport_MeV = 0.;
  double edep_ionizing_MeV = 0.;
  long long steps = 0;
  double primary_niel_diagnostic_MeV = 0.;
  double primary_niel_transport_MeV = 0.;
  long long events = 0;
  double edep_squared_MeV2 = 0.;
  double niel_diagnostic_squared_MeV2 = 0.;
  double niel_transport_squared_MeV2 = 0.;
  double edep_ionizing_squared_MeV2 = 0.;
  double primary_niel_diagnostic_squared_MeV2 = 0.;
  double primary_niel_transport_squared_MeV2 = 0.;
  // Research estimator; never added to Geant4 deposited energy.
  double si_coulomb_MeV = 0.;
  double si_hadronic_MeV = 0.;
  double si_unsupported_path_nm = 0.;
  double si_coulomb_squared_MeV2 = 0.;
  double si_hadronic_squared_MeV2 = 0.;
  double si_combined_squared_MeV2 = 0.;
};

// Exact run-level scorers.  They keep the scientific totals independent from
// how many individual step rows are retained for the browser trace preview.
class RadiationRun final : public G4Run {
public:
  RadiationRun(std::size_t layer_count, int depth_bins);
  void ScoreStep(int layer, int depth_bin, double edep_MeV,
                 double niel_diagnostic_MeV, double niel_transport_MeV,
                 double edep_ionizing_MeV, bool primary,
                 double si_coulomb_MeV = 0., double si_hadronic_MeV = 0.,
                 double si_unsupported_path_nm = 0.);
  // One call per primary event and layer records second moments including
  // zero-deposit events. This is required for an unbiased Monte-Carlo error.
  void ScoreEvent(int layer, const RadiationScore& event_score);
  const RadiationScore& Layer(std::size_t index) const;
  const RadiationScore& Depth(std::size_t layer, int bin) const;
  int DepthBins() const { return fDepthBins; }
  void Merge(const G4Run* run) override;

private:
  int fDepthBins;
  std::vector<RadiationScore> fLayers;
  std::vector<RadiationScore> fDepth;
};
