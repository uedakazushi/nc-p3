"""Five-mark and genus three covers of the reflection families."""

from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from reflection_icosahedron import (b, boundary, c, eight, fiber_product, invariants,
                                    k, monodromy, quintic, s, u)


class IcosahedronTests(unittest.TestCase):
    def test_quintic(self):
        self.assertEqual(quintic(), (-sp.Rational(9261, 32), 1024*c**2-19296*c+533871))

    def test_genus_three(self):
        self.assertEqual(fiber_product(), -2**112*3**9*5**7*k**14*(k+256)**2)

    def test_inverse(self):
        i2, i3, ratio = invariants()
        self.assertEqual(i2, -1788384116736000)
        self.assertEqual(i3, 138867493954387968000000)
        self.assertEqual(sp.expand(18095*ratio+2*(7*b**4-110224)), 0)

    def test_components(self):
        a, e = boundary()
        self.assertEqual(sp.expand(a), 4096+256*u**5)
        self.assertEqual(sp.expand(e), 256*u-135*u**4)

    def test_belyi(self):
        self.assertEqual(sp.cancel(16384*s**3*eight()-(135+10*s-s*s)**4), 0)

    def test_rank(self):
        self.assertEqual(monodromy(), (28, 21, 210, 20))


if __name__ == '__main__':
    unittest.main()
