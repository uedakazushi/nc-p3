import unittest

import sympy as sp

from computations import negative_cusp_position as cusp


class CuspPosition(unittest.TestCase):
    def test_mixed(self):
        X, t, a, c, b, d = cusp.X, cusp.t, cusp.a, cusp.c, cusp.b, cusp.d
        delta = sp.discriminant(cusp.mixed(), X).subs(t, 0)
        self.assertEqual(sp.expand(delta-(cusp.u*a+cusp.v*c)**2), 0)
        got = cusp.mixed_cancellation()
        for f, g in zip(got, (a*c*(b-d), a*d-b*c, c-a)):
            self.assertEqual(sp.expand(f-g), 0)

    def test_separate(self):
        a, c, n = cusp.a, cusp.c, cusp.n
        self.assertEqual(sp.expand(cusp.branch_equation()-(a-c)**2+4*a*c*n), 0)

    def test_newton(self):
        # Unique lowest terms in leading and constant coefficients on the open interval.
        X, t, u, v = cusp.X, cusp.t, cusp.u, cusp.v
        poly = sp.Poly(cusp.separate().subs(u, 1), X, t, v)
        for m in range(1, 15):
            for r in range(1-m, m):
                w = sorted((i*(m-r)+2*(k*m+j*r), i)
                           for (i, k, j), coeff in poly.terms())
                self.assertEqual(w[:2], [(2*m, 0), (2*m, 2)])
                self.assertGreater(w[2][0], 2*m)

    def test_middle(self):
        for m in range(1, 51):
            rows = cusp.component_table(m)
            self.assertEqual([i for i, (p, _) in rows.items() if p], [0, m])
            self.assertEqual([i for i, (p, q) in rows.items() if q and not p],
                             [] if m % 2 else [m//2])

    def test_parity(self):
        for N in (0, 1):
            exponent, sign = cusp.theta(N)
            self.assertEqual(exponent+N, 0)
            self.assertEqual(sign*cusp.theta(1-N)[1], -1)
