"""Run against an installed wheel, without importing the source tree."""
import math
import statistics
import unittest
from fractions import Fraction
from importlib.metadata import version

import atlas_tyche as t


class WheelTests(unittest.TestCase):
    def test_version(self):
        self.assertEqual(t.__version__, version("atlas-tyche"))

    def test_moments(self):
        data = [1, 2, 4, 5, 8]
        self.assertEqual(t.moments(data), (4, 7.5, math.sqrt(7.5)))
        self.assertEqual(t.moments(data, ddof=0)[1], statistics.pvariance(data))
        self.assertEqual(t.moments([3], ddof=0), (3, 0, 0))

    def test_robust(self):
        data = [5, 1, 2, 4, 3]
        self.assertEqual(t.robust_summary(data), (3, 1, 2))
        self.assertEqual(t.quantile(data, .25), 2)
        self.assertEqual(data, [5, 1, 2, 4, 3])
        skew, excess = t.shape([-1, 1])
        self.assertAlmostEqual(skew, 0)
        self.assertAlmostEqual(excess, -2)

    def test_cancellation(self):
        eps = math.ulp(1.0)
        for k in range(2, 12):
            for w in [1, 2**k - 1]:
                p = Fraction(w, 2**k)
                for scale in [-900, 0, 900]:
                    lo = -math.ldexp(float(w) + eps, scale)
                    hi = math.ldexp(float(2**k - w), scale)
                    for a in [lo, math.nextafter(lo, -math.inf), math.nextafter(lo, 0)]:
                        exact = float((1-p)*Fraction(a) + p*Fraction(hi))
                        self.assertEqual(t.quantile([a, hi], float(p)), exact)

    def test_pearson(self):
        self.assertEqual(t.pearson([1, 2, 4], [-3, -6, -12]), -1)

    def test_coverage(self):
        self.assertEqual(t.conformal_radius(list(range(9)), .05), math.inf)
        for n in range(1, 65):
            for alpha in [.05, .1, .25, .5, math.nextafter(.5, 0), .9]:
                rank = math.ceil((n + 1) * (1 - Fraction(alpha)))
                self.assertEqual(t.conformal_radius(list(range(n, 0, -1)), alpha),
                                 rank if rank <= n else math.inf)

    def test_replay(self):
        self.assertEqual(t.bootstrap_indices(8, seed=42), [1, 0, 6, 5, 0, 1, 6, 0])
        self.assertNotEqual(t.bootstrap_indices(8, seed=42, replicate=1),
                            t.bootstrap_indices(8, seed=42))

    def test_invalid(self):
        for func, args in [(t.moments, ([],)), (t.quantile, ([1], -1)),
                           (t.quantile, ([math.nan], .2)), (t.shape, ([2, 2],)),
                           (t.robust_summary, ([math.inf],)),
                           (t.pearson, ([2], [2, 3])), (t.pearson, ([2, 2], [1, 2])),
                           (t.conformal_radius, ([-1], .1))]:
            with self.assertRaises(ValueError):
                func(*args)
        with self.assertRaises(ValueError):
            t.moments([1, 2], ddof=2)
        with self.assertRaises(ValueError):
            t.bootstrap_indices(0, seed=0)


if __name__ == "__main__":
    unittest.main()
