from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from plane_node_cubic import A, B, coordinates, gradient, line_equation, s, singular, smooth, t, u, v, y


class PlaneNodeCubic(unittest.TestCase):
    def test_joins(self):
        form = line_equation(smooth())
        self.assertEqual(sp.expand(form-A*B*(A*(t-s*s)+B*(s-t*t))), 0)
        self.assertEqual(sp.rem(form.subs(t, s*s), s**4-s, s), 0)

    def test_smooth_and_eckardt(self):
        f = smooth()
        for i in coordinates:
            eqs = [f.diff(j).subs(i, 1) for j in coordinates]
            basis = sp.groebner(eqs, *(j for j in coordinates if i != j))
            self.assertTrue(basis.contains(sp.S.One))
        self.assertEqual(sp.expand(f.subs(v, 0)-u*y*(y-u)), 0)

    def test_multiple_fixed_point(self):
        self.assertEqual(gradient(singular(), (2, 2, 1, 1)), (0, 0, 0, 0))
        self.assertEqual(sp.rem(s**4+3-4*s, (s-1)**2, s), 0)


if __name__ == "__main__":
    unittest.main()
