"""Check the short obstructions and the contact divisor of the Walsh family."""

from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
import walsh_plane_walls as walls


class WallTests(unittest.TestCase):
    def test_short_list(self):
        self.assertEqual(walls.wall_table(), {
            ('I', 0): {-2, -10, -18, -26}, ('I', -8): {-2, -10}, ('I', -6): {-6, -14},
            ('II', -1): {-2}, ('III', 0): {-2}, ('IV', 0): {-6}, ('IV', -2): {-2}})
        self.assertEqual(walls.norm_squares(), [-14, -10, -8, -6, -4, -2])

    def test_roots_and_curves(self):
        for a in walls.positive_roots():
            self.assertEqual((walls.inner(a, a), walls.inner(walls.K, a)), (-2, 0))
        roots, curves, rest = walls.strata()
        self.assertEqual(roots, {i for i in range(1, 128) if not i.bit_count() % 2})
        self.assertEqual((len(curves), len(rest)), (28, 36))
        self.assertTrue(all(z.bit_count() % 2 for z in rest | curves))

    def test_half(self):
        switches = walls.parity_switches()
        self.assertEqual(len(switches), 63)
        for r, z in switches.items():
            self.assertEqual(((r & z).bit_count() % 2, z.bit_count() % 2), (1, 0))
        self.assertEqual(walls.admitted(), 552960)

    def test_contact(self):
        self.assertEqual(walls.discriminants(), (768, 384))
        self.assertEqual([1 - 3*n*n for n in (1, 3)], [-2, -26])
