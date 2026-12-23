"""Projective one-shifts, exceptional central coefficients and sixfold orbits."""
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from sixfold_graded import equivalent, normalize


def block(c, d, b=None):
    return c.row_join(b if b is not None else sp.zeros(2)).col_join(sp.zeros(2).row_join(d))


def triangular(d=1, a=0, b=0, r=0, s=0, v=0):
    d = sp.Rational(d)
    return sp.Matrix([[1, d*a, b, v], [0, 1/d, a, s], [0, 0, 1/d**2, r], [0, 0, 0, d]])


def first(r, s, v=(0, 0), c=0, swap=False):
    m = sp.diag(1, r, s, -1 if swap else 1)
    if swap:
        m.col_swap(1, 2)
    m[:3, 3] = sp.Matrix([c, *v])
    return m


class SixfoldTests(unittest.TestCase):
    def check(self, kind, left, right, answer):
        self.assertEqual(equivalent(kind, left, right), answer)
        self.assertEqual(equivalent(kind, 2*right, -3*left), answer)

    def test_a_translations_and_permutations(self):
        self.check('A', first(1, 2, (3, 0), 5), first(2, 1, (4, 2), -5), True)
        self.check('A', first(1, 2, (3, 0), 5), first(2, 1, (4, 2), 5), False)
        self.check('A', first(1, 1, (1, 0)), first(1, 1, (1, 1)), False)
        self.check('A', first(2, 3, swap=True), first(1, 6, (2, 3), 7, True), True)
        self.check('A', first(1, 1, swap=True), first(1, 1, (1, 0), 2, True), False)
        self.check('A', first(1, 1, swap=True), first(1, 1, (1, 1), 2, True), True)

    def test_b_smith_specializations(self):
        # Only two possible signs for the torus parameter move b to 4b.
        self.check('B', triangular(b=1, s=8), triangular(b=4, s=2, v=11), True)
        self.check('B', triangular(b=1, s=8), triangular(b=4, s=1), False)
        self.check('B', triangular(r=1), triangular(r=2, s=2), True)
        self.check('B', triangular(r=1), triangular(b=1), False)
        self.check('B', triangular(-1, b=1, s=2), triangular(-1, b=2, s=1), True)
        self.check('B', triangular(-1, b=1, s=2), triangular(-1, b=2, s=2), False)
        self.check('B', triangular(2), triangular(2, 1, 2, 3, 4, 5), True)
        self.check('B', triangular(2), triangular(3), False)
        self.check('B', triangular(v=1), sp.eye(4), False)

    def test_c_two_axes_and_nonsplit_multiplier(self):
        def twist(a):
            return block(sp.Matrix([[0, a], [1, 0]]), sp.Matrix([[0, -a], [1, 0]]))

        self.check('C', twist(1), twist(2), True)
        self.check('C', twist(-3), twist(2), True)
        c = sp.diag(2, sp.Rational(1, 2))
        self.check('C', block(c, c, sp.eye(2)), block(c, c, c), True)
        self.check('C', block(c, c, sp.eye(2)), block(c, c, 2*sp.eye(2)), False)
        m = sp.eye(2)
        self.check('C', block(m, m, m), block(m, m, sp.diag(1, -1)), True)
        self.check('C', block(m, m, sp.diag(1, 0)), block(m, m, sp.diag(0, 1)), True)
        self.check('C', block(m, m, sp.diag(1, 0)), block(m, m, sp.ones(2)), False)

    def test_d_jordan_parameters(self):
        j = sp.Matrix([[1, 1], [0, 1]])
        c = sp.diag(1, 2)
        self.check('D', block(c, j, sp.diag(1, 0)), block(c, j, -sp.eye(2)), True)
        self.check('D', block(c, j, sp.diag(1, 0)), block(c, j, 2*sp.eye(2)), False)
        self.check('D', block(j, j, sp.ones(2)), block(j, j, sp.Matrix([[5, 3], [-1, 2]])), True)
        self.check('D', block(j, j, sp.eye(2)), block(j, j, sp.diag(1, -1)), False)
        self.check('D', block(j, j, sp.eye(2)), block(j, j, sp.diag(-3, 1)), True)
        self.check('D', block(j, j, sp.ones(2)), block(j, j, 2*sp.ones(2)), False)
        self.check('D', block(sp.eye(2), j, sp.ones(2)), block(sp.eye(2), j, sp.diag(1, 0)), False)

    def test_polynomial_invariant_factors(self):
        def companion(a):
            m = sp.eye(4)[:, [1, 2, 3, 0]]
            m[0, 3] = a
            return m

        self.check('O', companion(1), companion(3), True)
        a = sp.diag(1, 1, 1, 2)
        b = a.copy()
        b[0, 1] = 1
        self.check('O', a, b, False)
        self.check('O', a, sp.diag(1, 1, 1, 3), False)
        self.check('O', b, -b.T, True)

    def test_conjugation_and_invalid_input(self):
        j = sp.Matrix([[1, 1], [0, 1]])
        x = block(j, j, sp.Matrix([[1, 2], [3, 4]]))
        h = block(sp.Matrix([[1, 1], [0, 2]]), j.T, j)
        for kind, p, g in (
                ('A', first(1, 1, (1, 0), 3), first(4, 5, (0, 2), 1, True)),
                ('B', triangular(1, 1, 3, 1, 2, 3), triangular(3, 3, 2, 1, 7, 4)),
                ('C', block(sp.eye(2), j, j), block(sp.diag(1, 2), sp.diag(2, 1), j)),
                ('D', x, h), ('O', x, h.T)):
            with self.subTest(kind=kind):
                self.check(kind, p, g*p*g.inv(), True)
                with self.assertRaises(ValueError):
                    normalize(kind, sp.zeros(4))
        for kind in 'ABCD':
            with self.assertRaises(ValueError):
                normalize(kind, sp.diag(1, 2, 3, 4))


class CentralExchangeTests(unittest.TestCase):
    def test_ordered_marks_and_exchange(self):
        def rel(q, f):
            r = sp.zeros(16, 6)
            for n, (i, j, c) in enumerate((
                    (0, 1, 1), (0, 2, 1), (0, 3, 1), (2, 1, q),
                    (3, 1, 1/q), (3, 2, q))):
                r[4*i+j, n], r[4*j+i, n] = 1, -c
            r[0, 5], r[4, 5], r[5, 5] = (-x for x in f)
            return r

        a, z, b = sp.symbols('a z b', nonzero=True)
        identity = sp.eye(4)
        swap = identity[:, [0, 1, 3, 2]]
        for q in (-sp.S.One, sp.I):
            g = sp.diag(1, 1, q, 1/q)
            m = identity[:, [1, 0, 3, 2]]*sp.diag(1, 1, 1, -q**2)
            k = [m*g**(-j) for j in range(4)]
            for j in range(4):
                self.assertEqual(k[j-1], g.inv()*k[j])
                self.assertEqual(k[j]**2, sp.diag(1, 1, -q**2, -q**2))
                if q == -1:
                    self.assertEqual(swap*k[j]*swap, g*k[j])
            for f, u, c, reversible in (
                    ((1, 0, 0), a, 1, False), ((1, 1, 0), 1, 1, False),
                    ((0, 1, 0), a, a, True), ((1, 0, 1), -1, 1, True),
                    ((1, b, 1), 1, 1, True)):
                r = rel(q, f)
                pivots = [1, 2, 3, 9, 13, 14]
                self.assertEqual(r[pivots, :], sp.eye(6))

                def preserves(l, h):
                    s = sp.kronecker_product(l, h)*r
                    return all(sp.expand(x) == 0 for x in s-r*s[pivots, :])

                t = sp.diag(1, u, z, c/z)
                self.assertTrue(preserves(t, t))
                self.assertEqual(preserves(swap, swap), q == -1)
                for j in range(4):
                    self.assertEqual(preserves(k[j], k[(j+1) % 4]), reversible)
                if reversible:
                    expected = sp.diag(u, 1, c/z, z)
                    self.assertEqual(m*t*m.inv(), expected)

    def test_three_term_twist_adjacency(self):
        u, v = sp.symbols('u v', nonzero=True)
        def d(z):
            return sp.diag(1, 1, z, sp.S.One/z)

        i = sp.eye(4)[:, [0, 1, 3, 2]]
        k = sp.eye(4)[:, [1, 0, 3, 2]]*sp.diag(1, 1, 1, -1)
        g = d(-1)
        # The one-shift x*tau has square products x*phi(y) where
        # phi fixes D,I and sends K to g*K.
        iso = [(i, i), (k, g*k)]
        lines = [(sp.eye(4), sp.eye(4)), (i*k, i*g*k)]
        self.assertEqual(i*g*k, k*i)
        for l, pl in lines:
            left = d(u)*l
            for r, pr in lines:
                commute = left*d(v)*pr-d(v)*r*d(u)*pl
                self.assertEqual(all(sp.cancel(x) == 0 for x in commute), l == r)
                if l != r:
                    self.assertTrue(any(sp.cancel(x/(u*v)) in (2, -2) for x in commute))
            for j, (r, pr) in enumerate(iso):
                diff = left*pr-r*d(u)*pl
                numerators = [sp.cancel(x).as_numer_denom()[0] for x in diff if x]
                self.assertEqual(sp.Poly(sp.gcd_list(numerators), u).monic().as_expr(),
                                 u**2-(-1)**j)


if __name__ == '__main__':
    unittest.main()
