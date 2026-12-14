import tempfile
import unittest
from importlib.util import find_spec
from pathlib import Path

from pare_psd import compare, gamma_counts, gamma_csv


class Validation(unittest.TestCase):
    def test_count_check(self):
        for x in [(2, 1, 2), (1, -1, 0), (0, 0, 0), (5, True, 1), (4., 3, 1)]:
            with self.assertRaises(ValueError):
                gamma_counts(x, (2, 0, 1), drift=0)


@unittest.skipUnless(find_spec("scipy"), "Install the full extra for gamma and shape tests")
class Gamma(unittest.TestCase):
    def test_paper_and_boundary(self):
        t, c = (5675, 129, 749), (1894, 34, 32)
        r = gamma_counts(t, c, drift=[0, .03, .07], family_size=12).results[0]
        self.assertAlmostEqual(r["dtm"], .068332671573, 10)
        self.assertEqual([round(x) for x in r["scenarios"][1]["gain_per_10000"]], [-1473, -403])
        self.assertEqual([s["favors"] for s in r["scenarios"]], ["A", "A", "unresolved"])
        flip = gamma_counts((5675, 749, 129), (1894, 32, 34),
                            drift=[.03, r["dtm"]], family_size=12).results[0]
        self.assertEqual([s["favors"] for s in flip["scenarios"]], ["B", "unresolved"])
        self.assertEqual(flip["dtm"], r["dtm"])

    def test_lund(self):
        r = gamma_counts((947, 63, 19), (1550, 20, 10), drift=0, family_size=6).results[0]
        self.assertEqual(r["dtm"], 0.)
        self.assertEqual([round(x) for x in r["scenarios"][0]["gain_per_10000"]], [-162, 950])

    def test_rare_discordances(self):
        r = gamma_counts((2155315, 15, 234), (441234, 22715, 22784),
                         drift=[0, .03, 2], family_size=9).results[0]
        self.assertEqual(r["dtm"], 0.)
        for row in r["scenarios"]:
            self.assertEqual([round(x, 2) for x in row["gain_per_10000"]], [-1.33, .15])

    def test_bound_symmetry_and_maximum_drift(self):
        for t, c in [((50, 0, 0), (60, 0, 0)), ((50, 50, 0), (60, 0, 60)),
                     ((50, 2, 47), (60, 23, 18)), ((50, 15, 13), (60, 26, 10))]:
            options = dict(drift=[0, .01, .5, 1., 2.])
            x = gamma_counts(t, c, **options).results[0]
            y = gamma_counts((t[0], t[2], t[1]), (c[0], c[2], c[1]), **options).results[0]
            previous = [0., 0.]
            for i, (ab, ba) in enumerate(zip(x["scenarios"], y["scenarios"])):
                lo, hi = ab["gain_per_10000"]
                rev = ba["gain_per_10000"]
                self.assertAlmostEqual(lo, -rev[1])
                self.assertAlmostEqual(hi, -rev[0])
                if i:
                    self.assertLessEqual(lo, previous[0]+1e-9)
                    self.assertGreaterEqual(hi, previous[1]-1e-9)
                previous = [lo, hi]
            self.assertEqual(x["scenarios"][-1]["favors"], "unresolved")

    def test_calibration_and_family(self):
        with tempfile.TemporaryDirectory() as folder:
            def make(name):
                path = Path(folder)/name
                path.write_text("event_id,A,B,C,band\n"+"".join(
                    f"{name}{i},{i%4},{-i%4},{int(i%4>1)},{i//8}\n" for i in range(16)))
                return path
            opts = dict(target=make("target"), c1=make("C1"), c2=make("C2"), methods=["A", "B", "C"],
                        by="band", leakage=[.25, .5], drift=[0, .01, .02], reverse="B")
            report = gamma_csv(**opts)
            self.assertEqual(report.settings["family_size"], 12)
            self.assertEqual(len(list(report.rows())), 36)
            self.assertEqual(report.results[0]["oriented_cuts"], [2, -1])
            self.assertEqual(report.results[2]["calibration"]["rate_b"], 0)
            self.assertIn("DTM", report.html())
            report.save(Path(folder)/"report")
            with self.assertRaises(ValueError):
                gamma_csv(**opts, family_size=11)

    def test_shape(self):
        x = [i/20 + 4*j for j in range(2) for i in range(20)]
        report = compare(x, [v**3 for v in x], shape=True)
        self.assertEqual(report.results[0]["gates"][0]["exchange"], 0)
        self.assertIsNotNone(report.diagnostics["all"]["A"]["fom"]["value"])
        self.assertIn("RHM", report.html())
