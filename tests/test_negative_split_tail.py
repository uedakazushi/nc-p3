import unittest
from fractions import Fraction
from sympy import expand, symbols
from computations import negative_split_tail as tail


class TailTest(unittest.TestCase):
    def test_invariant_ring(self):
        self.assertTrue(tail.invariants())
        self.assertTrue(tail.central())

    def test_gluing(self):
        for args in [(1, 2, 3), (1, 1, 2), (2, 1, 1), (0, 0, 1), (1, 0, 0)]:
            for chart in tail.charts(*args):
                self.assertTrue(tail.central(chart))

    def test_transition(self):
        a, b, c = symbols('a b c')
        f, g = tail.charts(a, b, c)
        u, v = tail.u, tail.v
        self.assertEqual(expand(g.xreplace({u: u/v, v: 1/v})*v**3-f), 0)
        self.assertEqual(f.subs(u, 0), v**2)
        self.assertEqual(g.subs(u, 0), v)

    def test_volume(self):
        for i in range(6, 13):
            e = Fraction(i, 12)
            p, q, r = tail.volumes(e)
            self.assertEqual(p+q, r)
            self.assertTrue(p > 0)
            self.assertEqual(q > 0, e > Fraction(1, 2))

    def test_residue(self):
        x, w, s = tail.x, tail.w, tail.s
        from sympy import Matrix
        jac = Matrix([s*s*x, s*s*w]).jacobian([x, w])
        self.assertEqual(jac.det()/s**3, s)
