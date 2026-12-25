"""Level four, exactness modulo two, and minimal Picard ranks."""

from itertools import product
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
import walsh_plane_specialization as sp


class SpecializationTests(unittest.TestCase):
    def test_composition(self):
        for x in product(range(4), repeat=4):
            self.assertEqual(sp.phi(sp.psi(x)), sp.times(2, x))
            self.assertEqual(sp.psi(sp.phi(x)), sp.times(2, x))

    def test_minimal(self):
        for m, mp in product((1, 2, 4), repeat=2):
            w, wp = sp.sample(m, mp)
            self.assertTrue(sp.compatible(w, wp))
            self.assertEqual(sp.orders(w, wp), (m, mp))
            d = (m != 4) + (mp != 4)
            for u in (w, wp):
                self.assertEqual((len(u), len(sp.binary(u))), (4**d, 2**d))

    def test_small_pairs(self):
        for n in (2, 4):
            pairs = sp.line_pairs(n)
            self.assertTrue(pairs)
            for w, wp in pairs:
                a = sp.binary(w)
                b = sp.binary(wp)
                kernel = {x for x in a if not any(y % 2 for y in sp.phi(x))}
                self.assertEqual(kernel, sp.binary(map(sp.psi, b)))
                kernel = {x for x in b if not any(y % 2 for y in sp.psi(x))}
                self.assertEqual(kernel, sp.binary(map(sp.phi, a)))
                self.assertTrue(w == frozenset(map(sp.psi, wp))
                                or wp == frozenset(map(sp.phi, w)))

    def test_extension(self):
        for m, mp in product((1, 2), repeat=2):
            w, wp = sp.sample(m, mp)
            for a, b in ((m, 4), (4, mp)):
                x, y = sp.sample(a, b)
                self.assertTrue(x < w and y < wp)
