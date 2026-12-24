"""Minimum-degree completion and one-sided descent over QQ."""
from importlib.util import find_spec
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
HAS_FLINT = find_spec('flint') is not None
HAS_NUMPY = find_spec('numpy') is not None
if HAS_FLINT:
    from flint import fmpq, fmpq_poly
    from edge_completion import complete, minimum
    from edge_field import ONE, ZERO, Linear, edges_of, sparse
    from edge_outer import _rank_one, _reduce, conic, outer_basis, solve_conic
    from verify_edge_completion import anisotropic, examples
    from verify_edge_outer import nonsplit, verify
    from verify_finite_completion import unpack


@unittest.skipUnless(HAS_FLINT, 'requires python-flint')
class OuterTests(unittest.TestCase):
    def test_input_requirement(self):
        for data in ({'geometric_as': False}, {'geometric_as': True}):
            with self.assertRaises(ValueError):
                minimum(data)

    def test_descent(self):
        for a, b in ((145, 146), (2, -2), (-1, 2), (fmpq(3, 49), fmpq(-8, 25))):
            (x, y, z), reason = solve_conic(a, b)
            self.assertIsNone(reason)
            self.assertTrue(x or y or z)
            self.assertEqual(a*x*x+b*y*y, z*z)
        self.assertEqual(solve_conic(-3, -5)[1], ('real', -3, -5))
        self.assertEqual(solve_conic(3, 3)[1], ('residue', -1, 3, 3))
        self.assertEqual(solve_conic(77, -5)[1], ('residue', -5, 77, 11))
        with self.assertRaises(ArithmeticError):
            solve_conic(0, 5)

    def test_short_reflection(self):
        def check(point, a, b):
            x, y, z = _reduce(point, a, b)
            self.assertTrue(x or y or z)
            self.assertEqual(a*x*x+b*y*y, z*z)
            self.assertLessEqual(max(abs(x), abs(y), abs(z)), 8*max(abs(a), abs(b)))

        n = 10**80
        p, q, r = n*n-1, 2*n, n*n+1
        check((p, q, r), 1, 1)
        check((r, p, q), 1, -1)
        check((q, r, p), -1, 1)
        # The descent without reduction produces long intermediate vectors here.
        ans, reason = solve_conic(23515106894525378560000,
                                  fmpq(-1043436554638819543336790545715200000,
                                       1148198578834247))
        self.assertIsNone(reason)
        self.assertTrue(all(abs(u.numerator).bit_length() < 220 for u in ans))

    def test_isotropic_traceless_lift(self):
        field = Linear(fmpq_poly([0, 1]))
        h, g = [ZERO]*16, [ZERO]*16
        h[1], g[1], h[4], g[4] = 2*ONE, -2*ONE, ONE, ONE
        (x, y, z), reason = solve_conic(2, -2)
        self.assertTrue(reason is None and x and y and not z)
        for h[2] in (ZERO, ONE):
            out, (r,), _ = _rank_one((h, g, 2, -2), field)
            self.assertEqual(out.degree, 1)
            self.assertEqual(len(out.echelon(sparse(r[i:i+4]) for i in range(0, 16, 4))), 1)

    def test_hyperplane(self):
        # The commutative polynomial edge evaluated at e_0 has a three-plane image.
        field = Linear(fmpq_poly([0, 1]))
        edge = [{4*i+j: ONE, 4*j+i: -ONE} for i in range(4) for j in range(i)]
        (m,) = conic(edge, outer_basis(edge, field), field)
        self.assertTrue(any(m))
        self.assertFalse(any(x for j, x in enumerate(m) if j % 4))

    def test_split(self):
        r = anisotropic()
        data = complete(r, window=True)
        self.assertEqual(len(data['modulus']), 3)
        verify(r, data)
        data = complete(next(examples())[1], window=True)
        out = minimum(data, window=True)
        self.assertEqual(out['degree'], 1)
        field, top = unpack(out)
        self.assertIsNotNone(edges_of(top, field))

    @unittest.skipUnless(HAS_NUMPY, 'fast finite AS certificate uses NumPy')
    def test_two_obstructions(self):
        nonsplit()


if __name__ == '__main__':
    unittest.main()
