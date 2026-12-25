"""Lattices, normalized lifts and smooth branch examples for Walsh cuts."""

from itertools import product
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from walsh_eight import (
    BASIS, E, G, H, LIFT, P, Q, R, SWAP, U, discriminant_action,
    eigenforms, finite_group, normalized_lifts,
)


class TwoQuartics(unittest.TestCase):
    def test_hyperbolic_plane(self):
        self.assertEqual(BASIS.det(), -1)
        self.assertEqual(BASIS.T*G*BASIS, sp.diag(sp.Matrix([[0, -1], [-1, 0]]), 4, -16))
        x, y = E-P, P
        self.assertEqual(-2*x+3*y-H-R, Q)
        self.assertEqual(4*y-2*H-R, U)
        self.assertEqual(H-2*(x-y), Q+3*P-U)
        self.assertEqual(((2*H+R).T*G*(2*H-R))[0], 32)

    def test_changes(self):
        self.assertEqual(SWAP*LIFT, LIFT*SWAP)
        for a in [SWAP, LIFT]:
            self.assertEqual(a.T*G*a, G)
            self.assertEqual(discriminant_action(a**2), ((1, 0), (0, 1)))
        self.assertEqual(discriminant_action(SWAP), ((3, 8), (2, 9)))
        self.assertEqual(discriminant_action(LIFT), ((1, 8), (2, 9)))
        self.assertEqual(discriminant_action(SWAP*LIFT), ((3, 0), (0, 1)))

    def test_all_lifts(self):
        actions = {discriminant_action(s*SWAP**i*LIFT**j)
                   for s, i, j in product([-1, 1], range(2), range(2))}
        self.assertEqual(len(actions), 8)
        self.assertEqual(actions, finite_group())
        self.assertTrue(all((4*a*a-b*b) % 32 != 1
                            for a, b in product(range(4), range(16)) if b % 2))

    def test_normalization(self):
        # p=e1, q=2*f1+e2. The two lifts differ by 2h.
        rows = normalized_lifts()
        self.assertEqual([len(row) for row in rows], [4]*4)
        for row in rows:
            for a, b, c, d in row:
                self.assertIn(((a+2) % 4, b, (c+2) % 4, d), row)
                self.assertNotIn(((a+2) % 4, b, c, d), row)
        self.assertEqual(4**18*2, 2**37)

    def test_eigensystem(self):
        x, y = sp.symbols('x y')
        forms = eigenforms(x, y)
        self.assertEqual(len(forms), 6)
        for f in forms:
            self.assertEqual(sp.expand(f.subs({x: y, y: -x}, simultaneous=True)-sp.I*f), 0)
        for a, b in product([0, 1], repeat=2):
            def transform(f):
                return sp.cancel((x**(4*a)*y**(4*b))*f.subs(
                    {x: x**(1-2*a), y: y**(1-2*b)}, simultaneous=True))
            patch = list(map(transform, forms))
            self.assertTrue(all(f.subs({x: 0, y: 0}) == 0 for f in patch))
            self.assertTrue(any(sp.diff(f, z).subs({x: 0, y: 0}) != 0
                                for f in patch for z in (x, y)))

    def test_orders(self):
        self.assertEqual([2**m for m in range(1, 38) if not 20 % (2**(m-1))], [2, 4, 8])
        self.assertEqual([20//sp.totient(m)-1 for m in (4, 8)], [9, 4])


if __name__ == '__main__':
    unittest.main()
