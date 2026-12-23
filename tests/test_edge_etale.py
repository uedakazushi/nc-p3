"""Determinant-one lifts, projection of the scalar factors and projective maps."""
from importlib.util import find_spec
from pathlib import Path
from shutil import which
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
HAS_FLINT = find_spec('flint') is not None
HAS_SINGULAR = which('Singular') is not None
if HAS_FLINT:
    from flint import fmpq_mat, fmpq_poly
    from sympy import Rational, eye
    from edge_comparison import Edge, RATIONAL, _inner
    from edge_etale import (_coordinates, _forced, _matrices, _row_polynomial, _symmetrizers,
                            _unit, finite_maps)
    from edge_field import Linear, ONE, ZERO
    from edge_spectrum import Maps, Z, _poly, spectrum
    from verify_edge_etale import changed, check_pair, direct, examples, single_site, twist


@unittest.skipUnless(HAS_FLINT, 'requires python-flint')
class EdgeEtaleTests(unittest.TestCase):
    def test_projective_chart_and_adjugate(self):
        a, b = fmpq_mat([[1, 0], [0, 0]]), fmpq_mat([[-1, 0], [0, 1]])
        # The sum is not invertible. Find a chart without any zero value.
        self.assertTrue(_unit([a, b]).det())
        z = fmpq_mat([[0, 1], [1, 0]])
        # The all-ones row kills the (-1)-eigenline.
        f = z.charpoly()
        row = _row_polynomial(z, f, 0)
        for x in (-1, 1):
            v = fmpq_mat([[1, x]])*row
            self.assertTrue(v[0, 0])
            self.assertEqual(v*z, x*v)

    def test_two_scalars_without_elimination(self):
        # Model two geometric points and change the two target bases independently.
        a, b = fmpq_mat([[0, 1], [1, 0]]), fmpq_mat([[1, 0], [0, 1]])
        c, d = fmpq_mat([[1, 1], [0, 2]]), fmpq_mat([[1, 0], [-1, 1]])
        f, left, right = _coordinates(0, [c*a, c*b], [d*b, d*a])
        self.assertEqual(f.degree(), 2)
        self.assertEqual(f.gcd(f.derivative()), 1)
        for m in (left, right):
            p, q = map(fmpq_poly, m.tolist())
            self.assertEqual((p*p-q*q) % f, 0)
            self.assertEqual(q.gcd(f), 1)

    def test_large_coefficients(self):
        x = Rational(10**4500, 3)
        record = Maps(_poly(Z+x), eye(4)*x, eye(4)).record()
        value = '1'+'0'*4500+'/3'
        self.assertEqual(record['polynomial'], [value, '1'])
        self.assertEqual(record['left'][0], [value])

    def test_scalar_lengths(self):
        data = ['B|1', 'C|1|1/2|x(1)', 'C|2|-1|y(1)']
        i, x, y = _matrices(data, 16, 1, 1)
        self.assertEqual(i, 0)
        self.assertEqual(2*x[0][0, 0], 1)
        self.assertEqual(y[0][0, 0], -1)
        with self.assertRaises(ArithmeticError):
            _matrices(data, 4, 1, 1)
        with self.assertRaises(ArithmeticError):
            _matrices(data[:2], 16, 1, 1)

    def test_forced_partner(self):
        r, s = map(_inner, changed())
        a, = _symmetrizers(r)
        b, = _symmetrizers(s)
        self.assertTrue(a.det() and b.det())
        g = [ONE if i % 5 == 0 else ZERO for i in range(16)]
        h, = _forced(r, s, [g])
        self.assertEqual(h, [fmpq_poly([int(t)]) for t in b*a.inv()])
        self.assertEqual(_forced(r, _inner(twist(1, 1)), [g]), [])

    def test_errors(self):
        self.assertEqual(finite_maps([], [], RATIONAL, [], []).count, 0)
        with self.assertRaises(ValueError):
            finite_maps([], [], Linear(fmpq_poly([1, 0, 1])), [], [])
        with patch('edge_etale.shutil.which', return_value=None):
            with self.assertRaisesRegex(RuntimeError, 'Singular'):
                direct(single_site(), single_site())

    @unittest.skipUnless(HAS_SINGULAR, 'requires Singular')
    def test_noninjective(self):
        r = single_site()
        a = Edge(r)
        self.assertEqual(a.dimension, 30)
        self.assertIsNone(spectrum(a.inner, a.inner, *a._spaces(a), RATIONAL))
        data = a.projective_maps(a)
        self.assertEqual(check_pair(r, r, data.record()), [1, 4])
        self.assertEqual(data.left, data.right)
        r, s = changed()
        f = direct(r, s)
        self.assertEqual(check_pair(r, s, f.record()), [1, 4])
        self.assertNotEqual(f.left, f.right)

    @unittest.skipUnless(HAS_SINGULAR, 'requires Singular')
    def test_both_scalars(self):
        a, b = twist(1, 1), twist(2, 3)
        left, right = Edge(a), Edge(b)
        f = finite_maps(left.inner, right.inner, RATIONAL, *left._spaces(right))
        self.assertEqual(check_pair(a, b, f.record()), [4])
        self.assertEqual(left.projective_maps(right).count, f.count)

    def test_positive_stabilizer(self):
        r = list(examples())[-2][1]
        a = Edge(r)
        self.assertLess(a.dimension, 30)
        self.assertIsNone(a.projective_maps(a))
