import sys
import unittest
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from plane_cayley_sextic import (
    example, map_matrix, incidence, EXAMPLE, X, MONOMIALS, u, v, t, r, x,
    sextic, conductor,
)


class SexticTest(unittest.TestCase):
    def test_lift(self):
        a = map_matrix()
        self.assertEqual(a.shape, (15, 18))
        self.assertEqual(a.rank(), 15)
        for y in X:
            self.assertEqual(incidence(y*X), 0)

    def test_norm(self):
        f = EXAMPLE*sp.Matrix(MONOMIALS)
        eq = sextic(f).subs({u: t+r, v: t*r}).expand()
        d = incidence(f)
        self.assertEqual(eq, (d*d.subs({t: r, r: t}, simultaneous=True)).expand())

    def test_presentation(self):
        f = EXAMPLE*sp.Matrix(MONOMIALS)
        a, b = conductor(f)
        m = sp.Matrix([[a, -v*b], [b, a+u*b]])
        self.assertEqual(m.det().expand(), sextic(f))
        self.assertEqual([p.expand() for p in X.cross(f).subs(x, 1)],
                         [(u*a+v*b).expand(), (-a).expand(), (-b).expand()])

    def test_one_cusp(self):
        self.assertEqual(example(), (8, 0, 7, 0, 6))
