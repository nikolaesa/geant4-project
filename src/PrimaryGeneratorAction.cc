#include "PrimaryGeneratorAction.hh"
#include "G4Event.hh"
#include "G4ParticleGun.hh"
#include "G4ParticleTable.hh"
#include "G4IonTable.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"
#include "Randomize.hh"
#include <cmath>
#include <numeric>
#include <stdexcept>

PrimaryGeneratorAction::PrimaryGeneratorAction(const SimulationConfig& config)
    : fGun(std::make_unique<G4ParticleGun>(1)), fConfig(config) {
  G4ParticleDefinition* particle = nullptr;
  if (!config.custom_ion) {
    const auto particle_name = config.particle == "electron" ? "e-" : config.particle;
    particle = G4ParticleTable::GetParticleTable()->FindParticle(particle_name);
  }
  // GenericIon is registered by the physics list during initialization, which
  // occurs after the user action is constructed. Resolve custom ions lazily in
  // GeneratePrimaries instead of asking G4IonTable too early here.
  if (!config.custom_ion) {
    if (!particle) throw std::runtime_error("Unknown particle: " + config.particle);
    fGun->SetParticleDefinition(particle);
  }
  fGun->SetParticleEnergy(config.energy_MeV * MeV);
  G4ThreeVector direction(config.direction_x, config.direction_y, config.direction_z);
  fGun->SetParticleMomentumDirection(direction.unit());
  fGun->SetParticlePosition(G4ThreeVector(0., 0., -90. * mm));
}

PrimaryGeneratorAction::~PrimaryGeneratorAction() = default;

void PrimaryGeneratorAction::GeneratePrimaries(G4Event* event) {
  if (fConfig.custom_ion) {
    auto* ion = G4IonTable::GetIonTable()->GetIon(fConfig.ion_Z, fConfig.ion_A,
                                                   fConfig.ion_excitation_MeV * MeV);
    if (!ion) throw std::runtime_error("Unable to create configured custom ion");
    fGun->SetParticleDefinition(ion);
    fGun->SetParticleCharge(fConfig.ion_charge_e * eplus);
  }
  if (fConfig.angular_distribution == "cosine_front_hemisphere") {
    // A uniform flux through a plane has p(mu)=2*mu, mu=cos(theta).
    const auto mu = std::sqrt(G4UniformRand());
    const auto phi = CLHEP::twopi * G4UniformRand();
    const auto transverse = std::sqrt(std::max(0., 1. - mu * mu));
    fGun->SetParticleMomentumDirection(G4ThreeVector(transverse * std::cos(phi), transverse * std::sin(phi), mu));
    const auto total_nm = std::accumulate(fConfig.layers.begin(), fConfig.layers.end(), 0.0,
        [](double value, const LayerSpec& layer) { return value + layer.thickness_nm; });
    fGun->SetParticlePosition(G4ThreeVector((2. * G4UniformRand() - 1.) * 40. * mm,
                                             (2. * G4UniformRand() - 1.) * 40. * mm,
                                             -0.5 * total_nm * nm - 1. * um));
  }
  fGun->GeneratePrimaryVertex(event);
}
