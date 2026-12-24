"""Finite checks for contact curves with eight branch units."""

from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))

import cubic_contact_monodromy as mono
import cubic_contact_tetrahedron as tetra


class ContactTests(unittest.TestCase):
    def test_graph(self):
        mono.verify_graph()

    def test_word_convention(self):
        for a in mono.GENERATORS:
            for b in mono.GENERATORS:
                self.assertEqual(mono.mul(a, b), b.translate(a+bytes(229)))
                self.assertEqual(mono.inv(mono.mul(a, b)), mono.mul(b, a))

    def test_braid(self):
        v = tuple(sorted(mono.rotations())[:4])
        def product(gs):
            a = mono.ID
            for g in gs:
                a = mono.mul(a, g)
            return a
        for w in mono.moves(v, []):
            self.assertEqual(product(v), product(w))

    def test_monodromy(self):
        self.assertEqual(mono.census(), [
            (144, 27, 9, 8, None),
            (1944, 648, 27, 2, 3),
            (19440, 25920, 27, 0, 1),
        ])

    def test_tetrahedron(self):
        self.assertEqual(tetra.check_point(), 14)
        self.assertEqual(tetra.check_infinity(), [(1,), (1,), (1,)])


if __name__ == "__main__":
    unittest.main()
