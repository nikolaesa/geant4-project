#include "DetectorConstruction.hh"
#include "G4Box.hh"
#include "G4Element.hh"
#include "G4LogicalVolume.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4ProductionCuts.hh"
#include "G4Region.hh"
#include "G4SystemOfUnits.hh"
#include "G4VisAttributes.hh"
#include "G4VPhysicalVolume.hh"
#include "G4Material.hh"
#include "G4UserLimits.hh"
#include "G4ios.hh"
#include <algorithm>
#include <cmath>
#include <stdexcept>

DetectorConstruction::DetectorConstruction(SimulationConfig config)
    : fConfig(std::move(config)) {}

G4Material* DetectorConstruction::MakeMaterial(const MaterialSpec& spec) {
  auto* material = new G4Material(spec.id, spec.density_g_cm3 * g / cm3,
                                  static_cast<G4int>(spec.atoms.size()));
  double totalMass = 0.0;
  auto* nist = G4NistManager::Instance();
  for (const auto& [symbol, count] : spec.atoms) {
    auto* element = nist->FindOrBuildElement(symbol);
    if (!element) throw std::runtime_error("Unknown element: " + symbol);
    totalMass += count * element->GetA();
  }
  for (const auto& [symbol, count] : spec.atoms) {
    auto* element = nist->FindOrBuildElement(symbol);
    material->AddElement(element, count * element->GetA() / totalMass);
  }
  return material;
}

G4VPhysicalVolume* DetectorConstruction::Construct() {
  for (const auto& [id, spec] : fConfig.materials)
    fMaterials[id] = MakeMaterial(spec);

  const auto stackLength = StackThicknessNm() * nm;
  auto* worldMaterial = fMaterials.at("Vacuum");
  auto* worldSolid = new G4Box("World", 100. * mm, 100. * mm, 100. * mm);
  auto* worldLogical = new G4LogicalVolume(worldSolid, worldMaterial, "World");
  auto* worldPhysical = new G4PVPlacement(nullptr, {}, worldLogical, "World",
                                           nullptr, false, 0, true);
  worldLogical->SetVisAttributes(G4VisAttributes::GetInvisible());

  const auto xHalf = 40. * mm;
  const auto yHalf = 40. * mm;
  double z = -0.5 * stackLength;
  fLayerVolumes.clear();
  for (std::size_t i = 0; i < fConfig.layers.size(); ++i) {
    const auto& layer = fConfig.layers[i];
    const auto thickness = layer.thickness_nm * nm;
    auto* solid = new G4Box(layer.name + "Solid", xHalf, yHalf, 0.5 * thickness);
    auto* logical = new G4LogicalVolume(solid, fMaterials.at(layer.material),
                                        layer.name + "Logical");
    // The depth profile has fConfig.depth_bins bins.  Restricting a 150-µm
    // coverglass to a 10-nm step creates 15000 artificial steps/primary while
    // the result is reported in 1.5-µm bins.  Ten numerical steps per output
    // bin preserve a conservative resolution margin; thin active layers still
    // retain the user-selected max step.
    auto layerMaxStep = fConfig.max_step_nm;
    if (fConfig.adaptive_step_by_depth_bin) {
      const auto binMatchedStep = layer.thickness_nm / (10. * fConfig.depth_bins);
      layerMaxStep = std::max(layerMaxStep, binMatchedStep);
    }
    logical->SetUserLimits(new G4UserLimits(layerMaxStep * nm));
    const auto center = z + 0.5 * thickness;
    new G4PVPlacement(nullptr, G4ThreeVector(0., 0., center), logical,
                      layer.name, worldLogical, false, static_cast<int>(i), true);
    fLayerByVolume[logical] = static_cast<int>(i);
    fLayerVolumes.push_back(logical);

    auto* region = new G4Region(layer.name + "Region");
    region->AddRootLogicalVolume(logical);
    auto* cuts = new G4ProductionCuts;
    cuts->SetProductionCut(fConfig.production_cut_nm * nm, 0);
    cuts->SetProductionCut(fConfig.production_cut_nm * nm, 1);
    cuts->SetProductionCut(fConfig.production_cut_nm * nm, 2);
    cuts->SetProductionCut(fConfig.production_cut_nm * nm, 3);
    region->SetProductionCuts(cuts);
    z += thickness;
  }
  return worldPhysical;
}

void DetectorConstruction::ConstructSDandField() {}

int DetectorConstruction::FindLayer(const G4LogicalVolume* volume) const {
  const auto found = fLayerByVolume.find(volume);
  return found == fLayerByVolume.end() ? -1 : found->second;
}

double DetectorConstruction::StackThicknessNm() const {
  double total = 0.0;
  for (const auto& layer : fConfig.layers) total += layer.thickness_nm;
  return total;
}

double DetectorConstruction::LayerStartNm(int layer) const {
  double start = 0.;
  for (int index = 0; index < layer && index < static_cast<int>(fConfig.layers.size()); ++index)
    start += fConfig.layers.at(static_cast<std::size_t>(index)).thickness_nm;
  return start;
}

double DetectorConstruction::LayerThicknessNm(int layer) const {
  return fConfig.layers.at(static_cast<std::size_t>(layer)).thickness_nm;
}
