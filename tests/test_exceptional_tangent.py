"""The nodal cubic, its distinguished conic and the genus two fibration."""

from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from exceptional_tangent import cycles, descent, model, picard, q, sextic, x


class TangentTests(unittest.TestCase):
    def test_degree_six_map(self):
        j, disc = model()
        self.assertEqual(sp.cancel(j+6912*q**3/(q**3-1)**2), 0)
        self.assertEqual(sp.expand(disc+108*q*(q**3-1)**4*(q**3+1)**2), 0)

    def test_special_fibers(self):
        f = sextic(x, q)
        for value, n in [(0, 1), (-1, 1), (1, 2)]:
            g = f.subs(q, value)
            self.assertEqual(sp.degree(sp.gcd(g, g.diff(x)), x), n)

    def test_section_descent(self):
        self.assertTrue(descent())

    def test_section_lattice(self):
        l, d, m = picard()
        self.assertEqual((l, d, m), (2**9, 8**2, sp.eye(3)/2))

    def test_collisions(self):
        self.assertEqual(cycles(), (7, 1))


if __name__ == '__main__':
    unittest.main()
