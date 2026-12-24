import sys
import unittest
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from plane_geiser import X, coords, dual, branch, from_net  # noqa: E402
from verify_plane_dynamics import (  # noqa: E402
    check_forms, check_exceptional, chord, noncurvilinear,
)

x, y, z = coords
a, b, c = dual


class PlaneDynamicsTest(unittest.TestCase):
    def test_logarithmic(self):
        check_forms()

    def test_double_line(self):
        for A, B, C in [(x*x, y*y, x*y), (x*x, y*y, 0),
                        (x*x, 2*x*y, y*y), (0, x*x, y*y)]:
            f = (A, B, C)
            self.assertEqual(noncurvilinear(f), (0, 0, 1))
            q, r = sp.div(branch(f), c*c, a, b, c)
            self.assertEqual(r, 0)
            self.assertTrue(sp.Poly(q, a, b, c).is_sqf)
        self.assertIsNone(noncurvilinear((y*y, z*z, x*x)))

    def test_inverse(self):
        for f in [(x*x, y*y, x*y), (3*x*y, x*x+2*y*y, x*x), (0, x*x, y*y)]:
            d, R, net = chord(f)
            self.assertEqual(d, 2+sp.Poly(R, *coords).total_degree())
            source, dest = X.cross(sp.Matrix(f)), X.cross(from_net(net))
            self.assertTrue(source.cross(dest).applyfunc(sp.expand).is_zero_matrix)

    def test_change_of_frame(self):
        f = sp.Matrix([x*x, 2*x*y, y*y])
        g = sp.Matrix([[1, 0, 1], [0, 1, 2], [1, 1, 1]])
        v = g.inv()*X
        h = g*f.subs(dict(zip(coords, v)), simultaneous=True)+(x+y)*X
        self.assertEqual(noncurvilinear(h), (1, 2, 1))
        self.assertEqual(chord(h)[0], chord(f)[0])

    def test_exceptional(self):
        d = check_exceptional()
        self.assertEqual([sum(k == i for k, v in d.values()) for i in range(1, 5)],
                         [2, 3, 5, 1])
        self.assertEqual(d['U1'], (3, sp.Rational(1, 2)))
        self.assertEqual(d['4'], (3, sp.Rational(2, 3)))


if __name__ == "__main__":
    unittest.main()
