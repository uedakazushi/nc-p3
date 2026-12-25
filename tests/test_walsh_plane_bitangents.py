from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
import walsh_plane_bitangents as W


class Bitangents(unittest.TestCase):
    def test_curves(self):
        curves = W.exceptional()
        for a in curves:
            self.assertEqual(W.inner(a, a), -1)
            self.assertEqual(W.inner(a, W.K), 1)
        residues = {W.residue(a) for a in curves}
        self.assertEqual(len(residues), 56)
        self.assertEqual(residues, {z for z in range(256) if W.square(z) % 4 == 3})

    def test_quadratic(self):
        forms = set()
        for e in map(W.residue, W.exceptional()):
            values = tuple(W.form(e, z) for z in W.space())
            self.assertEqual(values.count(0), 28)
            self.assertEqual(values, tuple(W.form(e ^ 255, z ^ 255) for z in W.space()))
            forms.add(values)
        self.assertEqual(len(forms), 28)

    def test_polarization(self):
        for a in W.space():
            for b in W.space():
                f = W.form(2, a) ^ W.form(2, b) ^ W.form(2, a ^ b)
                self.assertEqual(f, (a & b).bit_count() % 2)

    def test_incidence(self):
        rows, degrees = W.incidences()
        self.assertEqual(len(rows), 288)
        self.assertEqual(set(rows.values()), {2})
        self.assertEqual(len(degrees), 28)
        self.assertEqual(set(degrees.values()), {72})
        self.assertEqual(576*5040//2, (2**9)*3*15*63)
