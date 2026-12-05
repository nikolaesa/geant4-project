// Reuse the unchanged Sb2S3 calculation to isolate the material change.
#define main sb2s3_original_main
#include "../sb2s3_geant4_ddd/ddd_geant4.cc"
#undef main

int main() {
  std::cout << "# Geant4 " << G4Version << "\n";
  std::cout << "energy_MeV,threshold_eV,bins,niel_MeV_cm2_g,alt_MeV_cm2_g,tmax_eV\n";
  std::cout << std::setprecision(12);
  for (double energy : {0.1,0.3,1.,5.,10.,50.,100.}) {
    for (int bins : {1024,4096}) {
      const auto r=calculate_element(energy,Target{"Si",14,1},21.,bins);
      std::cout << energy << ",21," << bins << ',' << r.mass_stopping << ','
                << r.integration_by_parts << ',' << r.tmax_ev << '\n';
    }
  }
}
