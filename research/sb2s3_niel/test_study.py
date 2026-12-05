import csv
import tempfile
import unittest
from pathlib import Path

from run_study import estimate, interpolate, load_table


class NielStudyTests(unittest.TestCase):
    def test_source_reference_values(self):
        table = load_table()
        self.assertAlmostEqual(interpolate(table, .1), .31457, places=5)
        self.assertAlmostEqual(interpolate(table, .3), .13399, places=5)
        self.assertIsNone(interpolate(table, .00001))
        self.assertIsNone(interpolate(table, .5))

    def test_interpolation(self):
        table = [(.01, 2.), (.1, 1.), (.3, .5)]
        self.assertAlmostEqual(interpolate(table, .2), .75)
        self.assertEqual(interpolate(table, .01), 2.)
        self.assertEqual(interpolate(table, .3), .5)

    def test_path_weighting_and_depth_conservation(self):
        table = [(.01, 2.), (.1, 1.), (.3, .5)]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'transport_nt_steps_t0.csv'
            with path.open('w', encoding='utf-8', newline='') as stream:
                w = csv.writer(stream)
                w.writerow([0,1,2,'absorber','proton',205,100,0,0,0,0,.1,.1,0,0])
                w.writerow([1,1,2,'absorber','proton',215,100,0,0,0,0,.01,.01,0,0])
                w.writerow([1,2,2,'absorber','proton',215,100,0,0,0,0,.1,.1,0,0])
            result, depth = estimate(Path(tmp), table, 2)
        self.assertAlmostEqual(result['coefficient_MeV_cm2_g'], .3)
        self.assertAlmostEqual(result['coefficient_above_50keV'], .1)
        self.assertAlmostEqual(result['coefficient_below_50keV'], .2)
        self.assertAlmostEqual(result['dose_at_1e12_MeV_g']/1e12, .3)
        self.assertAlmostEqual(sum(depth), result['coefficient_MeV_cm2_g'])
        self.assertAlmostEqual(result['fraction_path_outside_table'], 0.)
        self.assertEqual(result['events_reaching_absorber'], 2)

    def test_out_of_range_is_reported_not_extrapolated(self):
        table = [(.01, 2.), (.1, 1.)]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'transport_nt_steps_t0.csv'
            with path.open('w', encoding='utf-8', newline='') as stream:
                csv.writer(stream).writerow([0,1,2,'absorber','proton',205,100,0,0,0,0,.001,.001,0,0])
            result, _ = estimate(Path(tmp), table, 2)
        self.assertEqual(result['coefficient_MeV_cm2_g'], 0.)
        self.assertEqual(result['fraction_path_outside_table'], 1.)


if __name__ == '__main__':
    unittest.main()
