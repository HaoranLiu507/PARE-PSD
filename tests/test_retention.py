import math
import unittest
from itertools import combinations, product

from pare_psd import compare, demo, exchange_weights


def auc(scores, pos):
    n = len(scores)
    return sum((scores[i] > scores[j]) + .5*(scores[i] == scores[j])
               for i in pos for j in range(n) if j not in pos)/(len(pos)*(n-len(pos)))


class Retention(unittest.TestCase):
    def test_demo(self):
        original, cube, _ = demo().results
        self.assertEqual(original["gates"][1]["pef"], .2)
        self.assertEqual(original["gates"][1]["reb"], [-1., 1.])
        self.assertEqual(original["joint"]["reb"], [0., 0.])
        self.assertEqual(original["joint"]["separate"], [-2., 2.])
        self.assertIsNone(original["delta_auc"])
        self.assertTrue(all(g["pef"] == 0 for g in cube["gates"]))

    def test_sharp_bounds_brute_force_with_ties(self):
        for a, b in product(product(range(2), repeat=4), repeat=2):
            for k in (1, 2, 3):
                r = compare(a, b, k=k, retention=[.25, .5, .75], contrast=[1, -2, .5]).results[0]
                populations = list(combinations(range(4), k))
                expected = [auc(b, pos)-auc(a, pos) for pos in populations]
                self.assertAlmostEqual(r["delta_auc"][0], min(expected))
                self.assertAlmostEqual(r["delta_auc"][1], max(expected))
                joint = [0.]*len(populations)
                for g, weight in zip(r["gates"], (1, -2, .5)):
                    wa, wb = exchange_weights(a, b, g["retention"])
                    self.assertAlmostEqual(sum(wa), g["m"])
                    self.assertAlmostEqual(sum(wb), g["m"])
                    diff = [y-x for x, y in zip(wa, wb)]
                    gain = [sum(diff[i] for i in pos) for pos in populations]
                    self.assertAlmostEqual(g["reb_k"][0], min(gain))
                    self.assertAlmostEqual(g["reb_k"][1], max(gain))
                    self.assertAlmostEqual(g["delta_gamma_leakage"][0], -max(gain)/(4-k))
                    self.assertAlmostEqual(g["delta_efficiency"][1], max(gain)/k)
                    self.assertAlmostEqual(g["reb"][1], sum(max(0, t) for t in diff))
                    self.assertLessEqual(g["pef"], g["pef_ceiling"]+1e-12)
                    joint = [x+weight*y for x, y in zip(joint, gain)]
                self.assertAlmostEqual(r["joint"]["reb_k"][0], min(joint))
                self.assertAlmostEqual(r["joint"]["reb_k"][1], max(joint))

    def test_orientation_and_quota(self):
        x = list(range(100))
        r = compare(x, [-i for i in x], reverse="B", retention=.145).results[0]
        self.assertEqual(r["gates"][0]["m"], 15)
        self.assertEqual(r["gates"][0]["exchange"], 0)
        self.assertEqual(exchange_weights([1, 2, 2, 2], [0]*4)[0], [0, 2/3, 2/3, 2/3])
        self.assertIsNone(compare([1, 1], [2, 3]).results[0]["spearman"])

    def test_invalid_inputs(self):
        for a, b in [([], []), ([1], [2]), ([2, 3], [1]), ([0, math.nan], [1, 2])]:
            with self.assertRaises(ValueError):
                compare(a, b)
        for options in [dict(k=True), dict(k=3), dict(retention=[.4, .45]), dict(contrast=[1, 2]),
                        dict(retention=0), dict(retention=1), dict(retention=.1), dict(reverse="Z")]:
            with self.assertRaises(ValueError):
                compare([1, 2, 3], [1, 2, 3], **options)
