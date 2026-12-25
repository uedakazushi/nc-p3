"""Exact discriminant form and primitive hyperplanes of the plane involution."""

from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
import walsh_plane_divisors as nl


class DivisorTests(unittest.TestCase):
    def test_discriminant_form(self):
        self.assertEqual(len({nl.split_form(z) for z in range(256)}), 256)
        for z in range(256):
            self.assertEqual((nl.negative_square(z) + 2*nl.square(z)) % 8, 0)
            a, u = nl.split_form(z)
            for e in [1 << i for i in range(8)]:
                b, v = nl.split_form(e)
                self.assertEqual(nl.split_form(z ^ e), (a ^ b, u ^ v))

    def test_normals(self):
        residues = {nl.residue(e) for e in nl.exceptional()}
        self.assertEqual(residues, {z for z in range(256) if nl.negative_square(z) % 8 == 2})
        for t in [*range(1, 9), 103, 10**5]:
            for z in residues:
                p, q, nn = nl.normal(t, z)
                self.assertEqual((p, q % 2, 2*p*q+nn), (2, 0, -2*(4*t-1)))

    def test_index(self):
        for t in range(1, 13):
            self.assertEqual(nl.discriminants(t), (256*(4*t-1), 128*(4*t-1)))

    def test_other_components(self):
        self.assertEqual(nl.imprimitive_walls(), [(7, 3, 1)])
        for t in range(1, 101):
            self.assertEqual(nl.multiples(t)[0], (1, t))
            for m, s in nl.multiples(t):
                self.assertEqual(m*m*(4*s-1), 4*t-1)
