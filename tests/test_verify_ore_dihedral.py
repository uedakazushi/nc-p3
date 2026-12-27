"""Exact checks of the two dihedral actions."""
from collections import Counter
import unittest

from computations.verify_ore_dihedral import (
    cycle_type, flip_residues, monodromy, orbit, signs,
)


class Dihedral(unittest.TestCase):
    def test_flip(self):
        self.assertEqual(flip_residues(), (0, 0, 0))

    def test_orbit(self):
        pts = orbit()
        x, y, z = pts[0]
        self.assertEqual(pts[4], (x, 1/(x*y), 1/(x*z)))
        self.assertEqual(len(set(pts)), 8)

    def test_signs(self):
        self.assertEqual(len(signs()), 16)
        self.assertTrue(all(sum(sign) % 2 == 0 for sign in signs()))

    def test_image(self):
        group = monodromy()
        self.assertEqual(len(group), 8)
        self.assertEqual(set(group.values()), {16})
        self.assertEqual({p[0] for p in group}, set(range(8)))
        self.assertEqual(Counter(map(cycle_type, group)),
                         {(1,)*8: 1, (2,)*4: 5, (4, 4): 2})
