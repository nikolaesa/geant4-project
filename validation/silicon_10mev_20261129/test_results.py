"""Internal consistency checks, not a claim of experimental validation."""
import csv
import math
from pathlib import Path
import statistics
import unittest

HERE = Path(__file__).resolve().parent


def read_csv(name):
    with (HERE / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


class Controls(unittest.TestCase):
    def test_same_seed_reproducible(self):
        self.assertEqual((HERE / "coulomb_samples.csv").read_bytes(),
                         (HERE / "coulomb_samples_repeat.csv").read_bytes())
        records = {x["case"]: x for x in read_csv("numerical_checks_summary.csv")}
        for key in ("primary_transport_nominal_MeV_cm2_g", "all_transport_nominal_MeV_cm2_g",
                    "primary_diagnostic_nominal_MeV_cm2_g"):
            self.assertEqual(records["one_step10"][key], records["one_step10_repeat"][key])

    def test_energy_quadrature_converges(self):
        records = read_csv("coulomb_quadrature.csv")
        for energy in [0.1, .99, 1., 1.01, 10.]:
            for threshold in [15., 21., 25.]:
                values = {int(x["bins"]): float(x["niel_coulomb_MeV_cm2_g"])
                          for x in records if float(x["energy_MeV"]) == energy
                          and float(x["threshold_eV"]) == threshold}
                self.assertEqual(set(values), {512, 2048, 8192})
                self.assertLess(abs(values[2048]/values[8192]-1), 1e-5)

    def test_sampling_against_same_model_quadrature(self):
        samples = read_csv("coulomb_samples.csv")
        for q in read_csv("coulomb_quadrature.csv"):
            if int(q["bins"]) != 8192:
                continue
            a = [x for x in samples if x["energy_MeV"] == q["energy_MeV"]
                 and x["threshold_eV"] == q["threshold_eV"]]
            self.assertEqual(len(a), 3)
            mean = statistics.mean(float(x["niel_coulomb_MeV_cm2_g"]) for x in a)
            se = math.sqrt(sum(float(x["monte_carlo_se_MeV_cm2_g"])**2 for x in a))/3
            self.assertLess(abs(mean-float(q["niel_coulomb_MeV_cm2_g"])), 5*se)

    def test_threshold_monotonic(self):
        records = read_csv("coulomb_quadrature.csv")
        for energy in [0.1, .99, 1., 1.01, 10.]:
            values = {float(x["threshold_eV"]): float(x["niel_coulomb_MeV_cm2_g"])
                      for x in records if float(x["energy_MeV"]) == energy and int(x["bins"]) == 8192}
            self.assertGreater(values[15.], values[21.])
            self.assertGreater(values[21.], values[25.])

    def test_nuclear_stopping_lower_cut_converges(self):
        records = read_csv("nuclear_stopping_convergence.csv")
        for energy in [.1, 1., 10.]:
            values = {float(x["integration_lower_eV"]): float(x["nuclear_stopping_MeV_cm2_g"])
                      for x in records if float(x["energy_MeV"]) == energy}
            self.assertLess(abs(values[.0001]/values[.00001]-1), 1e-4)


if __name__ == "__main__":
    unittest.main()
