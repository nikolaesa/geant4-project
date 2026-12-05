// Unpartitioned elastic nuclear stopping power, NOT thresholded damage NIEL.
// Numerical lower cutoffs are varied to check convergence toward zero.
#include "G4IonCoulombCrossSection.hh"
#include "G4NistManager.hh"
#include "G4PhysicalConstants.hh"
#include "G4Proton.hh"
#include "G4SystemOfUnits.hh"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <stdexcept>

int main(int argc, char** argv) {
  if (argc != 2) throw std::runtime_error("supply a NEW output CSV path");
  std::ifstream existing(argv[1]);
  if (existing.good()) throw std::runtime_error("refusing to overwrite output");
  std::ofstream out(argv[1]);
  if (!out) throw std::runtime_error("cannot open output");
  out << "energy_MeV,integration_lower_eV,bins,nuclear_stopping_MeV_cm2_g\n" << std::setprecision(12);
  const auto* p = G4Proton::Proton();
  const double z = 14., a = G4NistManager::Instance()->GetAtomicMassAmu(14);
  const double M = a*amu_c2, m = p->GetPDGMass();
  const int bins = 8192;
  for (double en : {0.1, 1., 10.}) {
    const double E = en*MeV, s = m*m+M*M+2*M*(E+m);
    const double tmax = 2*(E*(E+2*m)*M*M/s)/M;
    for (double cut : {0.00001, 0.0001, 0.001, 0.01, 0.1}) {
      const double low = cut*eV, logstep = std::log(tmax/low)/bins;
      auto above = [&](double t) {
        G4IonCoulombCrossSection x;
        x.Initialise(p, 1.-2.*t/tmax);
        x.SetupKinematic(E, M);
        x.SetupTarget(z, E, 0);
        return x.NuclearCrossSection();
      };
      double prior = above(low), integral = 0.;
      for (int i=0; i<bins; ++i) {
        const double right = low*std::exp(logstep*(i+1));
        const double next = (i+1 == bins) ? 0. : above(right);
        const double t = low*std::exp(logstep*(i+0.5));
        integral += (prior-next)*(t/MeV);
        prior = next;
      }
      out << en << ',' << cut << ',' << bins << ',' << integral/(cm*cm)*6.02214076e23/a << '\n';
    }
  }
}
