// Isolated analog Monte Carlo check of the screened-Coulomb recoil spectrum.
// Does not change the application physics list or write to perovskite history.
#include "G4Box.hh"
#include "G4CoulombScattering.hh"
#include "G4IonCoulombScatteringModel.hh"
#include "G4LogicalVolume.hh"
#include "G4NistManager.hh"
#include "G4ParticleGun.hh"
#include "G4PhysListFactory.hh"
#include "G4ProcessManager.hh"
#include "G4ProductionCutsTable.hh"
#include "G4Proton.hh"
#include "G4RunManager.hh"
#include "G4Step.hh"
#include "G4Track.hh"
#include "G4VPhysicalVolume.hh"
#include "G4SystemOfUnits.hh"
#include "G4UserEventAction.hh"
#include "G4UserRunAction.hh"
#include "G4UserSteppingAction.hh"
#include "G4VPhysicsConstructor.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "G4PVPlacement.hh"
#include "Randomize.hh"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <stdexcept>

namespace {
struct Scores {
  double event=0., sum=0., squared=0.;
  long events=0, above=0, local=0, explicit_recoil=0;
};

class Detector : public G4VUserDetectorConstruction {
public:
  explicit Detector(double thickness) : fThickness(thickness) {}
  G4VPhysicalVolume* Construct() override {
    auto* nist=G4NistManager::Instance();
    auto* world = new G4LogicalVolume(new G4Box("world",1*mm,1*mm,1*mm),
                                      nist->FindOrBuildMaterial("G4_Galactic"),"world");
    auto* slab = new G4LogicalVolume(new G4Box("silicon",.5*mm,.5*mm,fThickness/2),
                                     nist->FindOrBuildMaterial("G4_Si"),"silicon");
    new G4PVPlacement(nullptr,{},slab,"silicon",world,false,0);
    return new G4PVPlacement(nullptr,{},world,"world",nullptr,false,0);
  }
private: double fThickness;
};

class SingleScatterPhysics : public G4VPhysicsConstructor {
public:
  SingleScatterPhysics() : G4VPhysicsConstructor("SiSingleScatterCheck") {}
  void ConstructParticle() override {}
  void ConstructProcess() override {
    auto* manager = G4Proton::Proton()->GetProcessManager();
    auto* processes = manager->GetProcessList();
    int stopped=0;
    for (int i=0; i<manager->GetProcessListLength(); ++i) {
      auto* process=(*processes)[i];
      const auto name=process->GetProcessName();
      if (name=="msc" || name=="CoulombScat" || name=="nuclearStopping") {
        if (!manager->SetProcessActivation(process,false) || manager->GetProcessActivation(process))
          throw std::runtime_error("Could not disable overlapping proton process: " + std::string(name));
        ++stopped;
      }
    }
    if (stopped < 2) throw std::runtime_error("Expected proton scattering processes not found");
    auto* single = new G4CoulombScattering("SiSingleCoulomb",false);
    auto* model = new G4IonCoulombScatteringModel();
    model->SetPolarAngleLimit(0.);
    model->SetRecoilThreshold(0.);
    single->SetEmModel(model);
    single->SetBuildTableFlag(false);
    manager->AddDiscreteProcess(single);
    G4cout << "SI_SINGLE_CONTROL disabled proton msc, CoulombScat, nuclearStopping: " << stopped << G4endl;
  }
};

class Primary : public G4VUserPrimaryGeneratorAction {
public:
  Primary(double energy,double thickness) : gun(1) {
    gun.SetParticleDefinition(G4Proton::Proton());
    gun.SetParticleEnergy(energy);
    gun.SetParticleMomentumDirection({0.,0.,1.});
    gun.SetParticlePosition({0.,0.,-thickness/2-10*nm});
  }
  void GeneratePrimaries(G4Event* event) override { gun.GeneratePrimaryVertex(event); }
private: G4ParticleGun gun;
};

double Damage(double t) {
  if (t < 21*eV) return 0.;
  constexpr double z=14.;
  const double a=G4NistManager::Instance()->GetAtomicMassAmu(14);
  const double eps=11.5*(t/keV)*std::pow(z,-7./3.);
  const double k=.133*std::pow(z,2./3.)/std::sqrt(a);
  const double g=3*std::pow(eps,.15)+.7*std::pow(eps,.6)+eps;
  return t/(1+k*g);
}

class EventAction : public G4UserEventAction {
public:
  explicit EventAction(Scores& s) : score(s) {}
  void BeginOfEventAction(const G4Event*) override {score.event=0.;}
  void EndOfEventAction(const G4Event*) override {
    score.sum+=score.event;
    score.squared+=score.event*score.event;
    ++score.events;
  }
private: Scores& score;
};

class Stepping : public G4UserSteppingAction {
public:
  explicit Stepping(Scores& s) : score(s) {}
  void UserSteppingAction(const G4Step* step) override {
    if (step->GetTrack()->GetTrackID()!=1 || !step->GetPreStepPoint()->GetPhysicalVolume() ||
        step->GetPreStepPoint()->GetPhysicalVolume()->GetName()!="silicon") return;
    const auto* process=step->GetPostStepPoint()->GetProcessDefinedStep();
    if (!process || process->GetProcessName()!="SiSingleCoulomb") return;
    const double local=step->GetNonIonizingEnergyDeposit();
    if (local>0) {
      ++score.local;
      if (local>=21*eV) { ++score.above; score.event+=Damage(local)/MeV; }
    }
    for (const auto* recoil : *step->GetSecondaryInCurrentStep()) {
      const auto* creator=recoil->GetCreatorProcess();
      if (!creator || creator->GetProcessName()!="SiSingleCoulomb" ||
          recoil->GetDefinition()->GetAtomicNumber()!=14) continue;
      ++score.explicit_recoil;
      const double t=recoil->GetKineticEnergy();
      if (t>=21*eV) { ++score.above; score.event+=Damage(t)/MeV; }
    }
  }
private: Scores& score;
};
}

int main(int argc,char** argv) {
  if (argc!=6) throw std::runtime_error("usage: si_single_scattering energy_MeV thickness_nm events seed NEW_RESULT.json");
  const double energy=std::stod(argv[1]), thickness=std::stod(argv[2]);
  const int events=std::stoi(argv[3]);
  const long seed=std::stol(argv[4]);
  std::ifstream existing(argv[5]);
  if (existing.good()) throw std::runtime_error("refusing to overwrite output");
  G4Random::setTheSeed(seed);
  Scores scores;
  auto* manager=new G4RunManager;
  manager->SetUserInitialization(new Detector(thickness*nm));
  G4ProductionCutsTable::GetProductionCutsTable()->SetEnergyRange(100*eV,100*TeV);
  G4PhysListFactory factory;
  auto* physics=factory.GetReferencePhysList("QGSP_BIC_AllHP");
  if (!physics) throw std::runtime_error("QGSP_BIC_AllHP unavailable");
  physics->RegisterPhysics(new SingleScatterPhysics);
  manager->SetUserInitialization(physics);
  manager->SetUserAction(new Primary(energy*MeV,thickness*nm));
  manager->SetUserAction(new EventAction(scores));
  manager->SetUserAction(new Stepping(scores));
  manager->Initialize();
  manager->BeamOn(events);
  const double mean=scores.sum/scores.events;
  const double se=std::sqrt(std::max(0.,(scores.squared/scores.events-mean*mean)/(scores.events-1)));
  const double density=G4NistManager::Instance()->FindOrBuildMaterial("G4_Si")->GetDensity()/(g/cm3);
  const double areal=density*thickness*1e-7;
  std::ofstream out(argv[5]);
  if (!out) throw std::runtime_error("cannot open output");
  out << std::setprecision(12) << "{\n  \"energy_MeV\": " << energy
      << ",\n  \"thickness_nm\": " << thickness << ",\n  \"events\": " << scores.events
      << ",\n  \"seed\": " << seed << ",\n  \"threshold_eV\": 21"
      << ",\n  \"coulomb_damage_MeV_cm2_g\": " << mean/areal
      << ",\n  \"standard_error_MeV_cm2_g\": " << se/areal
      << ",\n  \"above_threshold_recoils\": " << scores.above
      << ",\n  \"local_recoils\": " << scores.local
      << ",\n  \"explicit_recoils\": " << scores.explicit_recoil << "\n}\n";
  delete manager;
}
