import unittest

import sympy as sp
from computations import negative_period_cover as period


class PeriodCoverTest(unittest.TestCase):
    def test_discriminant(self):
        self.assertEqual(period.resultant_check(), 0)

    def test_leading(self):
        a, c, j, u, v = period.a, period.c, period.j, period.u, period.v
        entries = list(period.table())
        self.assertEqual([x[1:3] for x in entries], [(0, 1), (1, 0), (0, 2)])
        forms = [(a*u+c*v)**2, -4*a*c*u*v, j**2*u**2]
        for row, f in zip(entries, forms):
            self.assertEqual(sp.expand(row[3]-f), 0)

    def test_cross_ratio(self):
        a, b, c, d, X = period.a, period.b, period.c, period.d, period.X
        ratio = (a-c)*(b-d)/((a-d)*(b-c))
        g = period.second((X-a)*(X-b), (X-c)*(X-d))
        self.assertEqual(sp.cancel(g/ratio-16*((a-d)*(b-c))**2), 0)

    def test_resolution(self):
        self.assertEqual(period.normalized_charts(), [period.s**2-sp.Symbol('w')]*2)

    def test_exchange(self):
        point = sp.symbols('T H x')
        image = period.exchange(*point)
        for f, g in zip(period.parameters(*point), period.parameters(*image)):
            self.assertEqual(sp.cancel(f-g), 0)
        for f, g in zip(point, period.exchange(*image)):
            self.assertEqual(sp.cancel(f-g), 0)
