// Independent, fixed-energy proton/Sb2S3 Coulomb damage-energy coefficient.
// Uses only Geant4's nuclear Coulomb cross section, no external NIEL tables.
// The elemental Lindhard approximation is an explicit additional model.
#include "G4IonCoulombCrossSection.hh"
#include "G4NistManager.hh"
#include "G4PhysicalConstants.hh"
#include "G4Proton.hh"
#include "G4SystemOfUnits.hh"
#include "G4Version.hh"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
struct Target { const char* symbol; int z; int multiplicity; };
struct ElementResult { double mass_stopping; double integration_by_parts; double atom_mass; double tmax_ev; };

ElementResult calculate_element(double incident_MeV, Target target, double threshold_ev, int bins) {
  if (incident_MeV <= 0 || threshold_ev <= 0 || bins < 2) throw std::invalid_argument("invalid inputs");
  const auto* proton = G4Proton::Proton();
  const double a = G4NistManager::Instance()->GetAtomicMassAmu(target.z);
  const double projectile_mass = proton->GetPDGMass();
  const double target_mass = a * amu_c2;
  const double kinetic = incident_MeV * MeV;
  const double s = projectile_mass*projectile_mass + target_mass*target_mass +
                   2*target_mass*(kinetic + projectile_mass);
  const double tmax = 2*kinetic*(kinetic+2*projectile_mass)*target_mass/s;
  const double threshold = threshold_ev*eV;
  if (tmax <= threshold) return {0., 0., a, tmax/eV};
  auto sigma_above = [&](double t) {
    G4IonCoulombCrossSection cross;
    cross.Initialise(proton, std::clamp(1. - 2.*t/tmax, -1., 1.));
    cross.SetupKinematic(kinetic, target_mass);
    cross.SetupTarget(target.z, kinetic, 0);
    return cross.NuclearCrossSection();
  };
  const double logstep = std::log(tmax/threshold)/bins;
  const double z = target.z;
  const double k = .133*std::pow(z, 2./3.)/std::sqrt(a);
  double sigma_previous = sigma_above(threshold), integral = 0.;
  for (int i=0; i<bins; ++i) {
    const double upper = i+1 == bins ? tmax : threshold*std::exp(logstep*(i+1));
    const double sigma_next = i+1 == bins ? 0. : sigma_above(upper);
    const double difference = sigma_previous - sigma_next;
    if (difference < -std::max(1e-300, std::abs(sigma_previous))*1e-10)
      throw std::runtime_error("Cumulative cross section is not monotonic");
    const double recoil = threshold*std::exp(logstep*(i+.5));
    const double eps = 11.5*(recoil/keV)*std::pow(z, -7./3.);
    const double g = 3.*std::pow(eps,.15) + .7*std::pow(eps,.6) + eps;
    const double lindhard = 1./(1.+k*g);
    integral += std::max(0.,difference) * (recoil/MeV) * lindhard;
    sigma_previous = sigma_next;
  }
  // Cross section [cm2/atom] times Avogadro/atomic mass [atoms/g].
  const double stopping = integral/(cm*cm)*6.02214076e23/a;
  if (!std::isfinite(stopping) || stopping < 0.) throw std::runtime_error("invalid stopping power");
  // Independent quadrature of the same Stieltjes integral using integration
  // by parts, with Simpson's rule on ln(T): f(Td) Sigma(Td) + int Sigma df.
  auto energy_weight = [&](double t) {
    const double eps = 11.5*(t/keV)*std::pow(z, -7./3.);
    const double g = 3.*std::pow(eps,.15) + .7*std::pow(eps,.6) + eps;
    return (t/MeV)/(1.+k*g);
  };
  auto derivative_log_weight = [&](double t) {
    const double eps = 11.5*(t/keV)*std::pow(z, -7./3.);
    const double g = 3.*std::pow(eps,.15) + .7*std::pow(eps,.6) + eps;
    const double dg_dlog = .45*std::pow(eps,.15)+.42*std::pow(eps,.6)+eps;
    return energy_weight(t)*(1.-k*dg_dlog/(1.+k*g));
  };
  double simpson=0.;
  for (int i=0; i<=bins; ++i) {
    const double t = i==bins ? tmax : threshold*std::exp(logstep*i);
    const double weighted = (i==bins ? 0. : sigma_above(t))*derivative_log_weight(t);
    simpson += weighted*((i==0||i==bins) ? 1. : (i%2 ? 4. : 2.));
  }
  const double alt=(energy_weight(threshold)*sigma_above(threshold)+simpson*logstep/3.)
                   /(cm*cm)*6.02214076e23/a;
  return {stopping, alt, a, tmax/eV};
}
}

int main(int argc, char** argv) {
  if (argc != 2) {std::cerr << "Usage: ddd_geant4 OUTPUT.csv\n"; return 2;}
  const std::string destination=argv[1];
  { std::ifstream existing(destination); if (existing.good()) throw std::runtime_error("refusing to overwrite result"); }
  std::ofstream out(destination);
  if (!out) throw std::runtime_error("cannot create output");
  std::cout << "Geant4 " << G4Version << "\n";
  out << "energy_keV,threshold_sb_eV,threshold_s_eV,bins,sb_mass_fraction,s_mass_fraction,"
         "sb_pure_MeV_cm2_g,s_pure_MeV_cm2_g,sb_contribution_MeV_cm2_g,"
         "s_contribution_MeV_cm2_g,total_MeV_cm2_g,alt_integration_MeV_cm2_g,tmax_sb_eV,tmax_s_eV\n";
  out << std::setprecision(12);
  const Target sb{"Sb",51,2}, sulfur{"S",16,3};
  for (double energy : {100., 300.}) {
    for (double threshold : {10., 20., 40.}) {
      for (int bins : {256,1024,4096}) {
        const auto rsb=calculate_element(energy/1000.,sb,threshold,bins);
        const auto rs=calculate_element(energy/1000.,sulfur,threshold,bins);
        const double totalmass=sb.multiplicity*rsb.atom_mass+sulfur.multiplicity*rs.atom_mass;
        const double wsb=sb.multiplicity*rsb.atom_mass/totalmass;
        const double ws=sulfur.multiplicity*rs.atom_mass/totalmass;
        const double sb_part=wsb*rsb.mass_stopping, s_part=ws*rs.mass_stopping;
        out << energy << ',' << threshold << ',' << threshold << ',' << bins << ',' << wsb << ',' << ws << ','
            << rsb.mass_stopping << ',' << rs.mass_stopping << ',' << sb_part << ',' << s_part << ','
            << sb_part+s_part << ',' << wsb*rsb.integration_by_parts+ws*rs.integration_by_parts << ','
            << rsb.tmax_ev << ',' << rs.tmax_ev << '\n';
      }
    }
  }
  if (!out) throw std::runtime_error("output write failed");
  std::cout << "Saved fixed-energy coefficients: " << destination << "\n";
}
