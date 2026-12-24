"""Two-shift maps and pullbacks of a target outer algebra."""
from importlib.util import find_spec
from pathlib import Path
from shutil import which
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
HAS_FLINT = find_spec('flint') is not None
HAS_SINGULAR = which('Singular') is not None
HAS_NUMPY = find_spec('numpy') is not None
if HAS_FLINT:
    from flint import fmpq_mat, fmpq_poly
    from edge_comparison import Edge
    from edge_etale import _matrices
    from edge_field import ONE, ZERO
    from edge_odd import _project
    from edge_opposite import OppositeMaps, _identity, _operators, two_relations
    from verify_edge_completion import anisotropic
    from verify_edge_opposite import degrees, nonsplit, walsh
    from verify_edge_shifts import changed, nodal_edges
    from verify_finite_completion import single_site


@unittest.skipUnless(HAS_FLINT, 'requires python-flint')
class OppositeTests(unittest.TestCase):
    def test_affine(self):
        # Two disjoint copies of QQ(sqrt(3)) with the unit in both factors.
        e = _identity(4)
        b = fmpq_mat([[0, 3, 0, 0], [1, 0, 0, 0], [0, 0, 0, 3], [0, 0, 1, 0]])
        one = fmpq_mat(4, 1, [1, 0, 1, 0])
        f, out = _project(one, [3*b-e, 2*e, b, 8*b], 2, affine=True)
        self.assertEqual(f.degree(), 2)
        u, v, t, w = map(fmpq_poly, out.tolist())
        self.assertEqual((t*t-3) % f, ZERO)
        self.assertEqual((u, v, w), (3*t-1, 2*ONE, 8*t))
        with self.assertRaises(ArithmeticError):
            _project(one, [b, e], 1, affine=True)

    def test_parameter_column(self):
        # Standard monomials of the invariant part are listed in reverse order.
        lines = ['B|b', 'C|1|1|b*x(1)', 'C|2|1|b*y(1)', 'C|3|3|1',
                 'B|1', 'C|1|1|x(1)', 'C|2|1|y(1)', 'C|3|1|b']
        one, x, y, b = _matrices(lines, 32, 1, 1, with_parameter=True)
        self.assertEqual(one, 1)
        self.assertEqual(x, y)
        self.assertEqual(b, fmpq_mat([[0, 1], [3, 0]]))
        e = _identity(2)
        g = [e if i == j else 0*e for i in range(4) for j in range(4)]
        d = [[fmpq_poly([0, 1])]+[ZERO]*15]
        self.assertEqual(list(_operators(g, b, d, fmpq_poly([-3, 0, 1]))), [b]+[0*e]*15)
        with self.assertRaises(ArithmeticError):
            list(_operators(g, b, d, fmpq_poly([-5, 0, 1])))

    def test_empty_and_infinite(self):
        x = Edge(anisotropic())
        self.assertIsNone(x.opposite_maps(x))
        self.assertIsNone(x.period_degrees())
        self.assertIsNone(two_relations(x, None))
        self.assertEqual(two_relations(x, OppositeMaps.empty()), [])
        self.assertEqual(OppositeMaps.empty().record(),
                         dict(shift=2, count=0, source_position=1, target_position=3,
                              polynomial=['1']))

    @unittest.skipUnless(HAS_SINGULAR, 'requires Singular')
    def test_split_and_alternating(self):
        e = Edge(next(nodal_edges()))
        a = e.opposite_maps(e)
        self.assertEqual(a.count, 2)
        self.assertEqual(len(a.record()['matrix']), 16)
        rows = single_site()
        x, y = Edge(rows), Edge(changed(rows))
        a = x.opposite_maps(y)
        self.assertEqual(a.model, 'alternating')
        self.assertEqual(a.target, y.inner)
        self.assertEqual(len(two_relations(x, x.opposite_maps(x))), 6)
        self.assertEqual(sorted(p.degree() for p, _ in a.polynomial.factor()[1]), [1, 4])
        self.assertEqual(a.record()['matrix'], x.projective_maps(y).record()['left'])

    @unittest.skipUnless(HAS_SINGULAR, 'requires Singular')
    def test_period_degrees(self):
        degrees()

    @unittest.skipUnless(HAS_SINGULAR and HAS_NUMPY, 'requires Singular and NumPy')
    def test_overlap(self):
        walsh()

    @unittest.skipUnless(HAS_NUMPY, 'requires NumPy for the AS certificate')
    def test_nonsplit(self):
        nonsplit()


if __name__ == '__main__':
    unittest.main()
