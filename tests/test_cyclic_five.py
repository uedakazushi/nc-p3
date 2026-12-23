"""Rational extraction of the parameter of a symmetric AS orbit."""
from importlib.util import find_spec
from itertools import combinations
from pathlib import Path
from shutil import which
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
HAS_FLINT = find_spec('flint') is not None
HAS_SINGULAR = which('Singular') is not None
if HAS_FLINT:
    from flint import fmpq_poly
    from sympy import Matrix, Rational, eye, kronecker_product
    from cyclic_five import Outside, _order_five, _parameters, _symmetric, _web, recognize
    from edge_spectrum import Maps, Z, _poly
    from verify_cyclic_five_double_point_as import relations
    from verify_edge_spectrum import twist
    from verify_edge_transport import single_site


@unittest.skipUnless(HAS_FLINT, 'requires python-flint')
class CyclicFiveTests(unittest.TestCase):
    def test_filter(self):
        # At 0 all four fifth roots occur, at 1 the trace vanishes, at 2 we have a scalar.
        g = Matrix([[0, 0, 0, -1], [1, 0, 0, -1], [0, 1, 0, -1], [0, 0, 1, -1]])
        h = g*(Z-1)*(Z-2) + eye(4)*Z*(Z-1)
        h += eye(4)[:, [1, 0, 3, 2]]*Z*(2-Z)
        p = _poly(Z*(Z-1)*(Z-2))
        u, q = _order_five(Maps(p, h, h).record())
        self.assertEqual(q, fmpq_poly([0, 1]))
        self.assertEqual(list(g), [int(y[0]) for y in u])
        with self.assertRaises(Outside):
            _order_five(Maps(p, eye(4), eye(4)).record())

    def test_no_squares(self):
        g = [fmpq_poly([int(i)]) for i in eye(4)]
        with self.assertRaisesRegex(Outside, 'diagonal'):
            _parameters([{}]*4, g, fmpq_poly([0, 1]))

    def test_symmetry(self):
        r = relations(-4)
        a, b = eye(4), eye(4)
        a[1, 0], b[3, 2] = 1, Rational(3, 5)
        moved = _symmetric(r*kronecker_product(a, b).T)
        self.assertEqual(moved.col_join(r*kronecker_product(b, b).T).rank(), 6)
        self.assertEqual(len(_web(moved)), 4)
        with self.assertRaisesRegex(Outside, 'symmetrizer'):
            recognize(twist(1, 1))
        with self.assertRaises(ValueError):
            recognize(r[:5, :])

    def test_infinite(self):
        r = eye(16)
        torus = Matrix.vstack(*(r[4*i+j, :]+r[4*j+i, :] for i, j in combinations(range(4), 2)))
        with self.assertRaisesRegex(Outside, 'positive'):
            recognize(torus)

    @unittest.skipUnless(HAS_SINGULAR, 'requires Singular')
    def test_collision(self):
        one = recognize(single_site())
        self.assertEqual(one, recognize(relations(0)))
        self.assertEqual(one['site_lengths'], [20])
        self.assertFalse(one['stable'])
        self.assertEqual(one['projective_group'], 'C5')
        double = recognize(relations(-4))
        self.assertEqual(double['parameter'], '-4')
        self.assertEqual(double['site_lengths'], [2]*10)
        self.assertTrue(double['stable'])

    @unittest.skipUnless(HAS_SINGULAR, 'requires Singular')
    def test_general_and_base_point(self):
        r, a, b = relations(Rational(5, 7)), eye(4), eye(6)
        a[3, 1], b[1, 4] = -2, 7
        result = recognize(b*r*kronecker_product(a, eye(4)).T)
        self.assertEqual(result['parameter'], '5/7')
        self.assertEqual(result['projective_group'], 'C5:C4')
        self.assertEqual(result['site_lengths'], [1]*20)
        with self.assertRaises(Outside):
            recognize(relations(1))
