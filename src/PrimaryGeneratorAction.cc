#include "PrimaryGeneratorAction.hh"
#include "G4Event.hh"
#include "G4ParticleGun.hh"
#include "G4ParticleTable.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"
#include <stdexcept>

PrimaryGeneratorAction::PrimaryGeneratorAction(const SimulationConfig& config)
    : fGun(std::make_unique<G4ParticleGun>(1)), fConfig(config) {
  const auto particle_name = config.particle == "electron" ? "e-" : config.particle;
  auto* particle = G4ParticleTable::GetParticleTable()->FindParticle(particle_name);
  if (!particle) throw std::runtime_error("Unknown particle: " + config.particle);
  fGun->SetParticleDefinition(particle);
  fGun->SetParticleEnergy(config.energy_MeV * MeV);
  G4ThreeVector direction(config.direction_x, config.direction_y, config.direction_z);
  fGun->SetParticleMomentumDirection(direction.unit());
  const auto stack = config.layers.empty() ? 0.0 : config.layers.front().thickness_nm;
  (void)stack;
  fGun->SetParticlePosition(G4ThreeVector(0., 0., -90. * mm));
}

PrimaryGeneratorAction::~PrimaryGeneratorAction() = default;

void PrimaryGeneratorAction::GeneratePrimaries(G4Event* event) {
  fGun->GeneratePrimaryVertex(event);
}
