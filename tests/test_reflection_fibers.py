from pathlib import Path
import sys
import unittest

from sympy import Matrix, Symbol

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from reflection_fibers import (  # noqa: E402
    C, F, G, O, P, Q, V0, V1, V2, W0, W2, Z, check, coset, cover_orders, curves,
    degrees, quotient_identities,
    polarizations, product, residual_discriminant, type_a,
)


class TestReflectionFibers(unittest.TestCase):
    def test_singular_members(self):
        self.assertEqual(residual_discriminant().expand(), -19683*(Symbol("beta")**4+256))

    def test_sections(self):
        self.assertEqual(G.det(), 36)
        for k, s in enumerate((O, P, Q)):
            self.assertEqual(coset(s), k)
            self.assertEqual(product(F, s), 1)
            self.assertEqual([product(s, x) for x in (O, P, Q)],
                             [-2*int(i == k) for i in range(3)])
            self.assertEqual([i for i, x in enumerate(C) if product(s, x)], [(-4*k) % 12])
            self.assertEqual([i for i, x in enumerate((V0, V1, V2)) if product(s, x)], [k])

    def test_quartics(self):
        self.assertEqual(check(3), (1, 2, 144))
        self.assertEqual(check(5), (0, 1, 400))
        h3, h5 = polarizations().values()
        self.assertEqual(product(h3, h5), 12)
        self.assertEqual(degrees(h3), {"C11": 4, "W1": 2, "P": 2, "Q": 4})
        self.assertEqual(degrees(h5), {"C7": 2, "C11": 2, "W0": 2, "Q": 2})

    def test_cover(self):
        for p, e in ((3, 1), (5, 3)):
            orders = cover_orders(e)
            h = polarizations()[p]
            self.assertTrue(all(orders[k] % p == 0 for k in degrees(h)))
            self.assertNotEqual(orders["C1"] % p, 0)
            self.assertEqual(sum((n*curves[k] for k, n in orders.items()), 0*O), 0*O)
        self.assertEqual(quotient_identities(), (0, 0))

    def test_midpoint(self):
        h3, h5 = polarizations().values()
        middle = (h3+h5)/2
        self.assertEqual(coset(middle), 2)
        self.assertEqual(product(middle, middle), 8)
        self.assertEqual(product(middle, C[7]), 1)
        for chain in [[V0, O]+C[:7], C[8:11], [V2, W2, Z], [V1]]:
            g = Matrix.hstack(*chain)
            self.assertEqual(g.T*G*g, -type_a(len(chain)))
            self.assertTrue((middle.T*G*g).is_zero_matrix)
        with self.assertRaises(ValueError):
            coset(middle/2)


if __name__ == "__main__":
    unittest.main()
