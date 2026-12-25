from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_two_gluing_class import addition, jets, k, l, n, point_check, t, u, w


class SepticGluingClass(unittest.TestCase):
    def test_polar_parts(self):
        i, j = jets()
        self.assertEqual(j, [l-u, -2*k*l+2*n*u])
        self.assertEqual(i[0], 0)
        self.assertEqual(sp.cancel(i[1] - ((1+w)*(l-1/l)*u-4*k*t)), 0)
        desired = -2*(1+w)*(k*(l*u+1)+(l-1/l)*u*n)+4*t*(k*k+k*n+l-1/l)
        self.assertEqual(sp.cancel(i[2]-desired), 0)

    def test_elliptic_difference(self):
        self.assertEqual(addition(), 0)

    def test_specialization(self):
        self.assertEqual(point_check(), (53, 10))


if __name__ == "__main__":
    unittest.main()
