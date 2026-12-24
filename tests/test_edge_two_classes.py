"""From one-periodic to two-periodic structures over their fields."""
from importlib.util import find_spec
from pathlib import Path
from shutil import which
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
HAS_FLINT = find_spec('flint') is not None
HAS_SINGULAR = which('Singular') is not None
if HAS_FLINT:
    from flint import fmpz_poly
    from edge_classes import _poly
    from edge_comparison import Edge
    from edge_opposite import OppositeMaps
    from edge_two_classes import _map, two_classes
    from verify_edge_completion import anisotropic
    from verify_edge_two_classes import nodal, polygons, symmetric
    from verify_symmetric_high_orders import relations, seven


@unittest.skipUnless(HAS_FLINT, 'requires python-flint')
class TwoClassTests(unittest.TestCase):
    def test_affine_rotation(self):
        # Swap the conjugate roots of t^2-2t-1 at a prime splitting sqrt(2).
        q = fmpz_poly([-1, -2, 1])
        a = q, [4, 5], [[0, 1]], [q]
        m = _map(a, a, [1, 0], 7)
        num, den = _poly(m['numerator']), _poly(m['denominator'])
        self.assertFalse((num-den*_poly(['2', '-1'])) % _poly(['-1', '-2', '1']))
        self.assertEqual(m['target_families'], [0])
        with self.assertRaises(ArithmeticError):
            _map(a, a, [0, 0], 7)

    def test_empty_and_infinite(self):
        e = Edge(anisotropic())
        self.assertIsNone(e.two_classes())
        a = two_classes(None, None, None, OppositeMaps.empty())
        self.assertEqual(a['periodic']['count'], 0)
        self.assertIsNone(a['rotation'])
        self.assertIsNone(a['square'])

    @unittest.skipUnless(HAS_SINGULAR, 'requires Singular')
    def test_fixed_classes(self):
        nodal()

    @unittest.skipUnless(HAS_SINGULAR, 'requires Singular')
    def test_rotation_with_free_orbits(self):
        polygons()

    @unittest.skipUnless(HAS_SINGULAR, 'requires Singular')
    def test_odd_stabilizers(self):
        a = symmetric(relations(seven()))
        self.assertEqual(a['periodic']['count'], 5)
        self.assertTrue(all(a['rotation']['fixed']))
        self.assertTrue(all(n == 1 for n in a['square']['fiber_sizes']))
        self.assertTrue(all(r['minimum_degree'] == 1 for r in a['square']['marked_fibers']))


if __name__ == '__main__':
    unittest.main()
