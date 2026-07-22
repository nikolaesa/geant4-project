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
}
}

RadiationRun::RadiationRun(std::size_t layer_count, int depth_bins)
    : fDepthBins(std::max(1, depth_bins)), fLayers(layer_count),
      fDepth(layer_count * static_cast<std::size_t>(std::max(1, depth_bins))) {}

void RadiationRun::ScoreStep(int layer, int depth_bin, double edep_MeV,
                             double niel_diagnostic_MeV,
                             double niel_transport_MeV,
                             double edep_ionizing_MeV) {
  if (layer < 0 || static_cast<std::size_t>(layer) >= fLayers.size()) return;
  const auto bin = std::clamp(depth_bin, 0, fDepthBins - 1);
  RadiationScore increment{edep_MeV, niel_diagnostic_MeV, niel_transport_MeV,
                           edep_ionizing_MeV, 1};
  Add(fLayers.at(static_cast<std::size_t>(layer)), increment);
  Add(fDepth.at(static_cast<std::size_t>(layer) * fDepthBins + bin), increment);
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
