import unittest

from computations.relative_limit import MONOMIALS, P, equations, exterior, lines, ranks


class RelativeLimit(unittest.TestCase):
    def test_trace_divisor(self):
        for a, b in lines(2):
            self.assertNotEqual(a, b)
            self.assertEqual((a[0]**2 * b[1]**2 - a[1]**2 * b[0]**2) % P, 0)
            for p in (a, b):
                self.assertEqual(sum(z*z for z in p) % P, 0)
                self.assertEqual(sum(i*z*z for i, z in enumerate(p)) % P, 0)

    def test_pencil_section(self):
        f = [int(i == j) for i, j in MONOMIALS]
        g = [i*int(i == j) for i, j in MONOMIALS]
        s = exterior(f, g)
        for a, b in lines(1):
            for row in equations(a, b):
                self.assertEqual(sum(x*y for x, y in zip(row, s)) % P, 0)

    def test_both_rulings(self):
        self.assertEqual(ranks(), (6, 20, 44, 45))
