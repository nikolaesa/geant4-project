"""Numerical sanity checks, not an external validation of the physical model."""
import csv
import math
import unittest
from pathlib import Path

ROOT=Path(__file__).resolve().parent
with (ROOT/'fixed_energy_validated.csv').open(encoding='utf-8',newline='') as f: DATA=list(csv.DictReader(f))
with (ROOT/'ddd_comparison_20ev.csv').open(encoding='utf-8',newline='') as f: COMPARISON=list(csv.DictReader(f))

class CalculationTests(unittest.TestCase):
    def test_grid_is_complete(self):
        self.assertEqual(len(DATA),18)
        self.assertEqual(len(COMPARISON),8)

    def test_mass_fractions_and_element_contributions(self):
        for r in DATA:
            self.assertAlmostEqual(float(r['sb_mass_fraction'])+float(r['s_mass_fraction']),1.,places=10)
            self.assertAlmostEqual(float(r['sb_contribution_MeV_cm2_g'])+float(r['s_contribution_MeV_cm2_g']),
                                   float(r['total_MeV_cm2_g']),places=10)
            self.assertTrue(math.isfinite(float(r['total_MeV_cm2_g'])))
            self.assertGreater(float(r['total_MeV_cm2_g']),0)

    def test_independent_quadrature_and_convergence(self):
        for r in DATA:
            if int(r['bins'])==4096:
                a=float(r['total_MeV_cm2_g']); b=float(r['alt_integration_MeV_cm2_g'])
                self.assertLess(abs(a/b-1),1e-6)
                coarse=next(x for x in DATA if x['energy_keV']==r['energy_keV'] and
                            x['threshold_sb_eV']==r['threshold_sb_eV'] and int(x['bins'])==256)
                self.assertLess(abs(float(coarse['total_MeV_cm2_g'])/a-1),1e-4)

    def test_threshold_monotonic_and_energies(self):
        for energy in ('100','300'):
            values=[float(next(r for r in DATA if r['energy_keV']==energy and
                                r['threshold_sb_eV']==str(t) and int(r['bins'])==4096)['total_MeV_cm2_g'])
                    for t in (10,20,40)]
            self.assertGreater(values[0],values[1]); self.assertGreater(values[1],values[2])
        self.assertTrue(all(float(r['tmax_sb_eV'])>float(r['threshold_sb_eV']) and
                            float(r['tmax_s_eV'])>float(r['threshold_s_eV']) for r in DATA))

    def test_dose_and_reference_consistency(self):
        for r in COMPARISON:
            f=float(r['fluence_protons_cm2'])
            self.assertTrue(math.isclose(float(r['paper_ddd_MeV_g']),float(r['paper_coefficient_MeV_cm2_g'])*f))
            self.assertTrue(math.isclose(float(r['geant4_ddd_MeV_g']),float(r['geant4_coefficient_MeV_cm2_g'])*f))

if __name__=='__main__': unittest.main()
