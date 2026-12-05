#include "RadiationRun.hh"

#include <algorithm>
#include <stdexcept>

namespace {
void Add(RadiationScore& destination, const RadiationScore& source) {
  destination.edep_MeV += source.edep_MeV;
  destination.niel_diagnostic_MeV += source.niel_diagnostic_MeV;
  destination.niel_transport_MeV += source.niel_transport_MeV;
  destination.edep_ionizing_MeV += source.edep_ionizing_MeV;
  destination.steps += source.steps;
  destination.primary_niel_diagnostic_MeV += source.primary_niel_diagnostic_MeV;
  destination.primary_niel_transport_MeV += source.primary_niel_transport_MeV;
  destination.events += source.events;
  destination.edep_squared_MeV2 += source.edep_squared_MeV2;
  destination.niel_diagnostic_squared_MeV2 += source.niel_diagnostic_squared_MeV2;
  destination.niel_transport_squared_MeV2 += source.niel_transport_squared_MeV2;
  destination.edep_ionizing_squared_MeV2 += source.edep_ionizing_squared_MeV2;
  destination.primary_niel_diagnostic_squared_MeV2 += source.primary_niel_diagnostic_squared_MeV2;
  destination.primary_niel_transport_squared_MeV2 += source.primary_niel_transport_squared_MeV2;
  destination.si_coulomb_MeV += source.si_coulomb_MeV;
  destination.si_hadronic_MeV += source.si_hadronic_MeV;
  destination.si_unsupported_path_nm += source.si_unsupported_path_nm;
  destination.si_coulomb_squared_MeV2 += source.si_coulomb_squared_MeV2;
  destination.si_hadronic_squared_MeV2 += source.si_hadronic_squared_MeV2;
  destination.si_combined_squared_MeV2 += source.si_combined_squared_MeV2;
}
}

RadiationRun::RadiationRun(std::size_t layer_count, int depth_bins)
    : fDepthBins(std::max(1, depth_bins)), fLayers(layer_count),
      fDepth(layer_count * static_cast<std::size_t>(std::max(1, depth_bins))) {}

void RadiationRun::ScoreStep(int layer, int depth_bin, double edep_MeV,
                             double niel_diagnostic_MeV,
                             double niel_transport_MeV,
                             double edep_ionizing_MeV, bool primary,
                             double si_coulomb_MeV, double si_hadronic_MeV,
                             double si_unsupported_path_nm) {
  if (layer < 0 || static_cast<std::size_t>(layer) >= fLayers.size()) return;
  const auto bin = std::clamp(depth_bin, 0, fDepthBins - 1);
  RadiationScore increment;
  increment.edep_MeV = edep_MeV;
  increment.niel_diagnostic_MeV = niel_diagnostic_MeV;
  increment.niel_transport_MeV = niel_transport_MeV;
  increment.edep_ionizing_MeV = edep_ionizing_MeV;
  increment.steps = 1;
  increment.si_coulomb_MeV = si_coulomb_MeV;
  increment.si_hadronic_MeV = si_hadronic_MeV;
  increment.si_unsupported_path_nm = si_unsupported_path_nm;
  if (primary) {
    increment.primary_niel_diagnostic_MeV = niel_diagnostic_MeV;
    increment.primary_niel_transport_MeV = niel_transport_MeV;
  }
  Add(fLayers.at(static_cast<std::size_t>(layer)), increment);
  Add(fDepth.at(static_cast<std::size_t>(layer) * fDepthBins + bin), increment);
}

void RadiationRun::ScoreEvent(int layer, const RadiationScore& event_score) {
  if (layer < 0 || static_cast<std::size_t>(layer) >= fLayers.size()) return;
  RadiationScore increment;
  increment.events = 1;
  increment.edep_squared_MeV2 = event_score.edep_MeV * event_score.edep_MeV;
  increment.niel_diagnostic_squared_MeV2 =
      event_score.niel_diagnostic_MeV * event_score.niel_diagnostic_MeV;
  increment.niel_transport_squared_MeV2 =
      event_score.niel_transport_MeV * event_score.niel_transport_MeV;
  increment.edep_ionizing_squared_MeV2 =
      event_score.edep_ionizing_MeV * event_score.edep_ionizing_MeV;
  increment.primary_niel_diagnostic_squared_MeV2 =
      event_score.primary_niel_diagnostic_MeV * event_score.primary_niel_diagnostic_MeV;
  increment.primary_niel_transport_squared_MeV2 =
      event_score.primary_niel_transport_MeV * event_score.primary_niel_transport_MeV;
  increment.si_coulomb_squared_MeV2 = event_score.si_coulomb_MeV * event_score.si_coulomb_MeV;
  increment.si_hadronic_squared_MeV2 = event_score.si_hadronic_MeV * event_score.si_hadronic_MeV;
  const double si_combined = event_score.si_coulomb_MeV + event_score.si_hadronic_MeV;
  increment.si_combined_squared_MeV2 = si_combined * si_combined;
  Add(fLayers.at(static_cast<std::size_t>(layer)), increment);
}

const RadiationScore& RadiationRun::Layer(std::size_t index) const {
  return fLayers.at(index);
}

const RadiationScore& RadiationRun::Depth(std::size_t layer, int bin) const {
  return fDepth.at(layer * static_cast<std::size_t>(fDepthBins) +
                   static_cast<std::size_t>(bin));
}

void RadiationRun::Merge(const G4Run* run) {
  G4Run::Merge(run);
  const auto* other = dynamic_cast<const RadiationRun*>(run);
  if (!other || other->fDepthBins != fDepthBins ||
      other->fLayers.size() != fLayers.size()) {
    if (!other) return;
    throw std::runtime_error("Incompatible RadiationRun instances during merge");
  }
  for (std::size_t i = 0; i < fLayers.size(); ++i) Add(fLayers[i], other->fLayers[i]);
  for (std::size_t i = 0; i < fDepth.size(); ++i) Add(fDepth[i], other->fDepth[i]);
}
