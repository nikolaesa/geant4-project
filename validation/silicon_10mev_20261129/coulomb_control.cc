// Independent silicon-only diagnostic, not a transport run and not a patch to
// the project. Samples Geant4's screened Coulomb cross-section above Ed and
// weights each recoil by an explicitly specified Lindhard partition function.
#include "G4IonCoulombCrossSection.hh"
#include "G4NistManager.hh"
#include "G4PhysicalConstants.hh"
#include "G4Proton.hh"
#include "G4SystemOfUnits.hh"
#include "Randomize.hh"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

int main(int argc, char** argv) {
  if (argc != 2) throw std::runtime_error("supply a NEW output CSV path");
  std::ifstream existing(argv[1]);
  if (existing.good()) throw std::runtime_error("refusing to overwrite output");
  std::ofstream output(argv[1]);
  if (!output) throw std::runtime_error("cannot open output");
  output << "energy_MeV,threshold_eV,seed,samples,cross_section_barn,tmax_keV,"
            "niel_coulomb_MeV_cm2_g,monte_carlo_se_MeV_cm2_g\n";
  output << std::setprecision(12);
  const auto* proton = G4Proton::Proton();
  const double z = 14.;
  const double atomic_mass = G4NistManager::Instance()->GetAtomicMassAmu(14);
  const double target_mass = atomic_mass * amu_c2;
  const double m = proton->GetPDGMass();
  const long n = 2000000;
  for (const double energy : {0.1, 0.99, 1., 1.01, 10.}) {
    const double ekin = energy * MeV;
    const double s = m*m + target_mass*target_mass + 2*target_mass*(ekin+m);
    const double pcm2 = ekin*(ekin+2*m)*target_mass*target_mass/s;
    const double tmax = 2*pcm2/target_mass;
    for (const double threshold : {15., 21., 25.}) {
      const double cost_limit = 1. - 2. * threshold * eV / tmax;
      for (const int seed : {82001, 82002, 82003}) {
        G4Random::setTheSeed(seed);
        G4IonCoulombCrossSection cross;
        cross.Initialise(proton, cost_limit);
        cross.SetupKinematic(ekin, target_mass);
        cross.SetupTarget(z, ekin, 0);
        const double sigma = cross.NuclearCrossSection();
        double sum = 0., sum2 = 0.;
        for (long i=0; i<n; ++i) {
          const double recoil = tmax * cross.SampleCosineTheta() / 2.;
          // Lindhard form for recoiling silicon in silicon. The complement of
          // electronic yield is the approximate energy fraction for damage.
          const double eps = 11.5 * (recoil/keV) * std::pow(z, -7./3.);
          const double k = 0.133 * std::pow(z, 2./3.) / std::sqrt(atomic_mass);
          const double g = 3. * std::pow(eps, 0.15) + 0.7 * std::pow(eps, 0.6) + eps;
          const double damage = recoil/MeV / (1. + k*g);
          sum += damage;
          sum2 += damage*damage;
        }
        // Explicit cgs conversion: cross section in cm², Avogadro per mole,
        // atomic mass in g/mol; result is MeV cm²/g.
        const double factor = sigma/(cm*cm) * (6.02214076e23/atomic_mass);
        const double mean = sum/n;
        const double se = std::sqrt(std::max(0., (sum2/n-mean*mean)/(n-1)));
        output << energy << ',' << threshold << ',' << seed << ',' << n << ','
               << sigma/barn << ',' << tmax/keV << ',' << factor*mean << ','
               << factor*se << '\n';
        output.flush();
      }
    }
  }
}
