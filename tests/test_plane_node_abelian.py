from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from plane_node_abelian import verify, matches, AFFINE, INFTY, SMOOTH, image


class PlaneNodeAbelian(unittest.TestCase):
    def test_ordinary_quotients(self):
        self.assertEqual(verify(), (720, 5, [720]*5))

    def test_reverse(self):
        source = [(x, 1) for x in AFFINE]+[INFTY]
        target = [(x, 1) for x in SMOOTH]
        order, pi, r = next(matches(source, target))
        for s, y in zip(source, order):
            self.assertEqual(image(pi, s), y)
            self.assertEqual(image(r, y), s)
        self.assertNotIn(image(r, order[-1]), source)

    def test_elliptic_inverse(self):
        x = sp.Symbol("x")
        j = lambda t: 256*(1-t+t*t)**3/(t*t*(1-t)**2)
        self.assertEqual(sp.cancel(j(1/x)-j(x)), 0)
        self.assertEqual(sp.cancel(j(1-x)-j(x)), 0)


if __name__ == "__main__":
    unittest.main()
