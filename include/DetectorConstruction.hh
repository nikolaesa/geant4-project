#pragma once

#include "SimulationConfig.hh"
#include "G4VUserDetectorConstruction.hh"
#include <map>
#include <memory>
#include <vector>

class G4LogicalVolume;
class G4Material;
class G4VPhysicalVolume;

class DetectorConstruction final : public G4VUserDetectorConstruction {
public:
  explicit DetectorConstruction(SimulationConfig config);
  G4VPhysicalVolume* Construct() override;
  void ConstructSDandField() override;

  int FindLayer(const G4LogicalVolume* volume) const;
  const std::vector<LayerSpec>& Layers() const { return fConfig.layers; }
  const SimulationConfig& Config() const { return fConfig; }
  double StackThicknessNm() const;
  double LayerStartNm(int layer) const;
  double LayerThicknessNm(int layer) const;

private:
  SimulationConfig fConfig;
  std::map<std::string, G4Material*> fMaterials;
  std::map<const G4LogicalVolume*, int> fLayerByVolume;
  std::vector<G4LogicalVolume*> fLayerVolumes;
  G4Material* MakeMaterial(const MaterialSpec& spec);
};
