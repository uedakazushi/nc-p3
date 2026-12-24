"""Walsh translation actions and the obstruction with two specified frames."""
from importlib.util import find_spec
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
HAS_FLINT = find_spec('flint') is not None
HAS_NUMPY = find_spec('numpy') is not None
if HAS_FLINT:
    from verify_walsh_frame_indices import H, V, arithmetic, dual, marked, signs, subset_sizes


@unittest.skipUnless(HAS_FLINT, 'requires python-flint')
class WalshFrameTests(unittest.TestCase):
    def test_shear_and_rotations(self):
        signs()

    def test_affine_commutators(self):
        def transform(t, a):
            return t[0] ^ a[0], t[1] ^ a[1] ^ dual(a[0])

        def add(u, v):
            return u[0] ^ v[0], u[1] ^ v[1]

        for t in H:
            fixed, commutators = set(), set()
            for b in H:
                v = add(transform(t, b), add(b, t))
                self.assertTrue(all(transform(t, add(a, b)) == add(add(transform(t, a), b), v)
                                    for a in H))
                if v == (0, 0):
                    fixed.add(b)
                commutators.add(v)
            self.assertEqual(fixed, {(0, z) for z in V})
            self.assertEqual(fixed, commutators)

    def test_marked_subsets(self):
        marked()
        # The semilinear action fixes each coordinate point even when it
        # translates the other sixteen in a second independent direction.
        h = {(i, 0) for i in V}
        self.assertIn(2, subset_sizes(h, (0, 1)))
        self.assertNotIn(2, subset_sizes(h, V))

    @unittest.skipUnless(HAS_NUMPY, 'requires NumPy for the short one-prime certificate')
    def test_rational_obstruction(self):
        arithmetic()
