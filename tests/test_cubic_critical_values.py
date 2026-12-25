from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from cubic_critical_values import (Q, L, hesse, matrix, flat, fermat, marked,
                                   metric_and_points, recover, degrees)


class CriticalValues(unittest.TestCase):
    def test_normal(self):
        ev, values = marked()
        self.assertEqual(len(set(values)), 8)
        self.assertEqual(sum(values), 0)
        self.assertEqual(ev.rank(), 6)
        g, _ = metric_and_points()
        self.assertEqual(g, matrix(fermat()))
        self.assertEqual(g.det(), -1)

    def test_flat(self):
        for k in (2, 3, -1):
            q, l = (2, 7, -5), (-1, 4, 3)
            change = flat(k).jacobian(Q+L).subs(dict(zip(Q, q)))
            self.assertEqual(matrix(hesse(k, q, l)), change.T*matrix(fermat())*change)

    def test_interpolate(self):
        self.assertEqual(recover(), (20, fermat()))

    def test_weights(self):
        self.assertEqual(degrees(), [22680, 34020, 68040])
