"""Frobenius comparison for the rank seventeen elliptic K3."""

import unittest
from computations import quantum_critical_reduction as red


class Reduction(unittest.TestCase):
    def test_good(self):
        for p in 7, 19, 23:
            self.assertTrue(red.good(p))
        for p in 11, 37:
            self.assertFalse(red.good(p))

    def test_direct(self):
        for p, d in [(7, 1), (7, 2), (7, 3), (19, 2), (23, 1)]:
            field = red.Field(p, d)
            total = sum(red.direct(field, u, v) for u, v in red.cubics(field))
            self.assertEqual(red.trace(field), total)

    def test_base(self):
        for p in 19, 23:
            def chi(z):
                return (pow(z, (p-1)//2, p)+1) % p - 1
            k = 2**18*pow(13, -6, p)
            s = 0
            for r in range(p):
                l = r*(1+r)**3
                a = 1+20*r-8*r**2
                s += sum(chi(x**3+a*x*x+16*l*x-k*l*l) for x in range(p))
            self.assertEqual(red.trace(red.Field(p, 1)), s)

    def test_frobenius(self):
        data = [(19, [1, 381, -512], [1, 18, 513, 9747], [19, -1, 28, -1, 19], 17),
                (23, [-38, 616, -29894], [1, 15, 598, 13754], [23, -8, 34, -8, 23], 6)]
        for p, sums, c, coeffs, det in data:
            a, b, f, g = red.certificate(p)
            self.assertEqual(a, sums)
            self.assertEqual(red.newton(b), c)
            self.assertEqual(f.all_coeffs(), coeffs)
            self.assertTrue(f.is_irreducible)
            self.assertEqual(g, det*(16 if p == 19 else 32)**2)
