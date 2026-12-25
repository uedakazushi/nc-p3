import unittest

from sympy import Rational, cancel

from computations import negative_marked_reduction as chart


class GoodReductionTest(unittest.TestCase):
    def test_identities(self):
        self.assertEqual(list(chart.identities()), [0]*10)

    def test_chart(self):
        self.assertEqual(len(chart.graph().polys), 3)
        self.assertEqual(chart.vector().subs({chart.d: 0, chart.n: 0}),
                         chart.y-chart.k)

    def test_ratio(self):
        alpha, beta, delta = chart.blowup()
        self.assertEqual(cancel(alpha.subs(chart.d, 0)+chart.p), 0)
        self.assertEqual(cancel((beta-alpha).subs(chart.d, 0)-chart.k), 0)
        self.assertEqual(delta.subs(chart.d, 0), 1)

    def test_nodes(self):
        for k in (0, 1, -1, 2):
            for t in (Rational(2), Rational(-1, 3)):
                a, h, H = chart.closed(k, k+t)
                self.assertEqual(a/H, k)
                self.assertEqual(64*H*t, -1)
                self.assertEqual((h-Rational(1, 64))/H, 1-k)
