#include "SiliconDamageEstimator.hh"
#include "G4IonCoulombCrossSection.hh"
#include "G4NistManager.hh"
#include "G4PhysicalConstants.hh"
#include "G4Proton.hh"
#include "G4SystemOfUnits.hh"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace {
double Coulomb(double energy, int bins) {
  const auto* proton = G4Proton::Proton();
  const double z = 14.;
  const double a = G4NistManager::Instance()->GetAtomicMassAmu(14);
  const double M = a*amu_c2, m = proton->GetPDGMass(), E = energy*MeV;
  const double s = m*m + M*M + 2*M*(E+m);
  const double tmax = 2*(E*(E+2*m)*M*M/s)/M;
  const double low = 21.*eV;
  if (tmax <= low) return 0.;
  const double logstep = std::log(tmax/low)/bins;
  auto above = [&](double t) {
    G4IonCoulombCrossSection cross;
    cross.Initialise(proton, 1.-2.*t/tmax);
    cross.SetupKinematic(E, M);
    cross.SetupTarget(z, E, 0);
    return cross.NuclearCrossSection();
  };
  double previous = above(low), integral = 0.;
  const double k = .133*std::pow(z, 2./3.)/std::sqrt(a);
  for (int i=0; i<bins; ++i) {
    const double next = i+1 == bins ? 0. : above(low*std::exp(logstep*(i+1)));
    const double t = low*std::exp(logstep*(i+.5));
    const double epsilon = 11.5*(t/keV)*std::pow(z, -7./3.);
    const double g = 3.*std::pow(epsilon,.15) + .7*std::pow(epsilon,.6) + epsilon;
    integral += (previous-next)*(t/MeV)/(1.+k*g);
    previous = next;
  }
  return integral/(cm*cm)*6.02214076e23/a;
}

double Interpolate(const std::vector<double>& xs, const std::vector<double>& ys,
                   double x, bool logx, bool logy) {
  auto hi = std::lower_bound(xs.begin(), xs.end(), x);
  if (hi == xs.begin()) return ys.front();
  if (hi == xs.end()) return ys.back();
  const auto index = static_cast<std::size_t>(hi-xs.begin());
  const double x0=xs[index-1], x1=xs[index], y0=ys[index-1], y1=ys[index];
  const double f = logx ? std::log(x/x0)/std::log(x1/x0) : (x-x0)/(x1-x0);
  return logy ? std::exp(std::log(y0)+f*std::log(y1/y0)) : y0+f*(y1-y0);
}
}

SiliconDamageEstimator::SiliconDamageEstimator(const SimulationConfig& config) {
  if (config.silicon_niel_mode != "si_proton_hybrid_v1")
    throw std::runtime_error("Silicon estimator constructed without opt-in");
  // Log-log interpolation on a dense grid; reproducible deterministic integral.
  constexpr int points=321, bins=512;
  for (int i=0; i<points; ++i) {
    const double e = 0.05*std::exp(std::log(10./0.05)*i/(points-1));
    fEnergy.push_back(e);
    fCoulomb.push_back(Coulomb(e,bins));
  }
  fEnergy.front()=.05;
  fEnergy.back()=10.;
  for (const auto& row : config.silicon_hadronic_reference.at("grid")) {
    fHadronEnergy.push_back(row.at("energy_MeV").get<double>());
    fHadron.push_back(row.at("hadronic_difference_MeV_cm2_g").get<double>());
  }
}

bool SiliconDamageEstimator::Evaluate(double energy, double& coulomb, double& hadronic) const {
  if (!std::isfinite(energy) || energy < .05 || energy > 10.) return false;
  coulomb = Interpolate(fEnergy, fCoulomb, energy, true, true);
  hadronic = Interpolate(fHadronEnergy, fHadron, energy, false, false);
  return true;
}
