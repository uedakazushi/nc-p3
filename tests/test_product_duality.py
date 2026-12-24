import sys
import unittest
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from product_duality import (  # noqa: E402
    divisor_polynomials, lattice_test, norm_web, orthogonal, section, smooth_curve,
)


class TestProductDuality(unittest.TestCase):
    def test_exchange(self):
        j = section()
        k = orthogonal(j)
        self.assertEqual(len(k), 5)
        self.assertTrue(all((x*y).trace() == 0 for x in j for y in k))
        self.assertEqual(sp.Matrix([list(a) for a in j+orthogonal(k)]).rank(), 5)
        self.assertEqual(smooth_curve(j), (120, 120))
        self.assertEqual(smooth_curve(k), (120, 120))

    def test_non_norm(self):
        self.assertEqual(norm_web(section()[1:]), ((56, 56), (220, 220)))

    def test_norm(self):
        j = section()
        x = sp.Matrix([1, 0, 0, 0])
        web = [j[0], j[2], 2*j[3]+3*j[1], j[4]-j[1]]
        self.assertTrue(all(x.dot(q*x) == 0 for q in web))
        self.assertEqual(norm_web(web), ((55, 56), (219, 220)))

    def test_divisors(self):
        base, a, b = divisor_polynomials(section())
        self.assertEqual((base.degree(), a.degree(), b.degree()), (4, 3, 3))
        self.assertTrue(base.is_sqf and a.is_sqf and b.is_sqf)

    def test_polarizations(self):
        self.assertEqual(lattice_test(), (True, True, 1, True, 4096))

    def test_invalid(self):
        with self.assertRaises(ValueError):
            orthogonal([sp.Matrix([[1, 0], [1, 1]])])
        with self.assertRaises(ValueError):
            smooth_curve(section()[1:])


if __name__ == "__main__":
    unittest.main()
