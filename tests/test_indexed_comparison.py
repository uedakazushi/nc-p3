"""Exact tests for indexed comparisons. Install requirements-symbolic.txt."""
from importlib.util import find_spec
from pathlib import Path
import json
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
HAS_FLINT = find_spec('flint') is not None
if HAS_FLINT:
    import sympy as sp
    import indexed_comparison as ic
    from verify_finite_rank_recognition import change, nodal, symmetric_sample, walsh_sample
    from verify_positive_rank_recognition import singular_extension, skew


@unittest.skipUnless(HAS_FLINT, 'requires python-flint')
class IndexedComparisonTests(unittest.TestCase):
    def test_polar_covariance_and_cyclic_order(self):
        w = sp.Matrix(16, 16, lambda i, j: (3*i*j+7*i-4*j+2) % 17 - 8)
        g = [sp.eye(4) for _ in ic.I]
        for i, a in enumerate(g):
            a[i, i] = i+2
            a[i, (i+1) % 4] = 3-i
        g[0].row_swap(2, 3)
        l, r = sp.kronecker_product(*g[:2]), sp.kronecker_product(*g[2:])
        new = -2*l*w*r.T
        d = sp.Matrix(16, 16, ic.polar(tuple(w)))
        moved = sp.Matrix(16, 16, ic.polar(tuple(new)))
        self.assertEqual(l.T*moved*r, (-2)**3*sp.prod(a.det() for a in g)*d)
        self.assertNotEqual(sum(x*y for x, y in zip(w, d)), 0)
        for i in ic.I:
            self.assertEqual(ic.polar(ic.rotate(tuple(w), i)), ic.rotate(tuple(d), i))
        self.assertEqual(ic.rotate(tuple(w), 1)[1], w[4, 0])

    def test_orbit_dimensions_at_equal_trace_signatures(self):
        from component_charts import six_charts
        charts = {c.name: c for c in six_charts()}
        p = ic.ASWindow(charts['P'].point())
        s = ic.ASWindow(charts['S'].point())
        self.assertEqual(p.signature(0), s.signature(0))
        self.assertEqual((p.orbit_dimension, s.orbit_dimension), (60, 57))
        with patch.object(ic, '_geometric_test', side_effect=AssertionError):
            self.assertIsNone(p.edge_equations(s))
            self.assertFalse(p.isomorphic(s))
        moved = ic.primitive(change(charts['Q'].point()) * sp.Rational(-2, 7))
        self.assertEqual([ic.orbit_dimension(ic.rotate(moved, k)) for k in ic.I], [59]*4)

    def test_periods_and_changed_frames(self):
        period_one = ic.ASWindow(symmetric_sample())
        period_two = ic.ASWindow(nodal(3))
        period_four = ic.ASWindow(walsh_sample())
        self.assertEqual([s.minimum_period() for s in (period_one, period_two, period_four)],
                         [1, 2, 4])
        self.assertFalse(period_two.isomorphic(period_one))
        self.assertIsNone(period_four.edge_equations(period_four, 2))
        for shift in (0, 1):
            left, right, forms = period_one.edge_equations(period_one, shift)
            self.assertEqual((left.cols, right.cols, len(forms)), (1, 1, 60))
            self.assertTrue(left.reshape(4, 4).det() and right.reshape(4, 4).det())
            self.assertFalse(any(m[0] for m in forms))
        moved = ic.ASWindow(-sp.Rational(5, 7)*change(walsh_sample()))
        self.assertTrue(period_four.isomorphic(moved))
        self.assertFalse(moved.isomorphic(period_four, 2))
        self.assertFalse(period_four.isomorphic(moved, 3))
        self.assertTrue(period_two.isomorphic(period_two, 2))

    def test_nontrivial_centralizer_and_zero_quartic(self):
        q = [[1]*4 for _ in ic.I]
        q[1][2], q[1][3], q[2][3] = 2, sp.Rational(-7, 2), sp.Rational(3, 16)
        w = ic.ASWindow(skew(q))
        poly = ic.ASWindow(skew([[1]*4 for _ in ic.I]))
        self.assertNotEqual(poly.quartic, 0)
        self.assertEqual(w.quartic, 0)
        self.assertIsNone(w.trace_tables())
        self.assertIsNone(poly.trace_tables())
        self.assertEqual(w.minimum_period(), 1)
        self.assertFalse(w.isomorphic(poly))
        self.assertEqual(poly.minimum_period(), 1)
        self.assertTrue(ic.ASWindow(change(skew([[1]*4 for _ in ic.I]))).isomorphic(poly))

    def test_one_edge_and_no_fallback_on_a_free_slot(self):
        source = ic.ASWindow(walsh_sample())
        # All entries of the edge equation must have the same convention.
        a = sp.Matrix(4, 4, lambda i, j: 4*i+j+int(i == j))
        b = sp.Matrix(4, 4, lambda i, j: i-3*j+int(i == j))
        s, t = source.edge(0), source.edge(1)
        forms = ic._edge_forms(s, t, a.reshape(16, 1), b.reshape(16, 1))
        perp = ic._kernel([[int(x) for x in row] for row in t.T.tolist()])
        actual = perp.T*sp.kronecker_product(a, b)*s
        self.assertTrue(any(actual))
        self.assertEqual([m[0] for m in forms], list(actual))
        self.assertFalse(ic._edge_test(s, t, sp.eye(16), sp.eye(4).reshape(16, 1)))
        with patch.object(ic, '_geometric_test', side_effect=AssertionError):
            ref = ic.ASWindow(nodal(3))
            self.assertTrue(ref.isomorphic(ref, 2))
            self.assertFalse(ref.isomorphic(ref, 1))

    def test_trace_tables_and_reconstruction(self):
        from flint import fmpq, fmpq_mat
        w = nodal(3)
        source = ic.ASWindow(w)
        tables = source.trace_tables()
        self.assertIsNotNone(tables)
        self.assertEqual(tables[:2], tables[2:])
        self.assertNotEqual(tables[0], tables[1])
        self.assertEqual(tables, ic.ASWindow(-sp.Rational(5, 7)*change(w)).trace_tables())
        moved = sp.Matrix(16, 16, ic.rotate(tuple(w), 1))
        self.assertEqual(tables[1:]+tables[:1], ic.ASWindow(moved).trace_tables())

        # Check both right multiplications and reconstruct the first edge.
        bases = []
        inv_grams = []
        for i in (0, 1):
            gens = source.matrices(i)[:2]
            words = ic._word_basis(gens)
            basis = fmpq_mat([(fmpq_mat(a)/fmpq(d)).entries() for a, d in words]).transpose()
            self.assertEqual(basis.rank(), 16)
            bases.append(basis)
            gram, t2, t3, _ = [fmpq_mat(16, 16, v) for v in tables[i]]
            inv_grams.append(gram.inv())
            for table, (gen, den) in zip((t2, t3), gens):
                right = fmpq_mat([(fmpq_mat(a*gen)/fmpq(d*den)).entries()
                                  for a, d in words]).transpose()
                self.assertEqual(basis*inv_grams[i]*table, right)

        mixed = fmpq_mat(16, 16, tables[0][3])
        coords = inv_grams[0]*mixed*inv_grams[1].transpose()
        flat = bases[0]*coords*bases[1].transpose()
        m = fmpq_mat(16, 16, [flat[4*a+c, 4*b+d] for a, b in ic.PAIRS for c, d in ic.PAIRS])
        edge = source.edge(0)
        joint = [m.tolist()[j]+[int(x) for x in edge.row(j)] for j in range(16)]
        self.assertEqual(m.rank(), 6)
        self.assertEqual(fmpq_mat(joint).rank(), 6)

    def test_word_selection_does_not_drop_bad_reductions(self):
        from flint import fmpz_mat
        p = 65521
        # Both generators reduce to zero while generating the full algebra over QQ.
        a = fmpz_mat(4, 4, [p*i if i == j else 0 for i, j in ic.PAIRS])
        b = fmpz_mat(4, 4, [p if (i+1) % 4 == j else 0 for i, j in ic.PAIRS])
        self.assertEqual(len(ic._word_basis([(a, 1), (b, 1)])), 16)
        self.assertIsNone(ic._word_basis([(a, 1), (a*a, 1)]))

    def test_elimination_over_the_algebraic_closure(self):
        unit = sp.eye(4)
        diag = sp.diag(1, 2, 3, 4)
        left = sp.Matrix.hstack(unit.reshape(16, 1), diag.reshape(16, 1))
        right = left.copy()
        # [x0:x1]=[y0:y1] with x1^2=2*x0^2. Neither point is rational.
        forms = [sp.Matrix([[0, 1], [-1, 0]]), sp.diag(-2, 1)]
        self.assertTrue(ic._geometric_test(forms, left, right))
        self.assertFalse(ic._geometric_test(forms+[sp.diag(1, 0)], left, right))
        # Only candidates with singular g, excluded by the inverse variable.
        bad = sp.Matrix.hstack(sp.diag(1, 0, 0, 0).reshape(16, 1), unit.reshape(16, 1))
        self.assertFalse(ic._geometric_test([sp.Matrix([[0, 0], [1, 0]]),
                                             sp.Matrix([[0, 0], [0, 1]])], bad, right))
        swap = unit.copy()
        swap.row_swap(0, 3)
        moved = sp.Matrix.hstack(swap.reshape(16, 1), (swap*diag).reshape(16, 1))
        self.assertTrue(ic._geometric_test(forms, left, moved))

    def test_input_and_as_checks(self):
        for w in (sp.zeros(16), sp.eye(4), singular_extension()):
            with self.assertRaises(ValueError):
                ic.ASWindow(w)
        with tempfile.TemporaryDirectory() as d:
            path = Path(d)/'w.json'
            path.write_text(json.dumps([True]*256))
            with self.assertRaises(ValueError):
                ic.load_window(path)
            path.write_text(json.dumps([str(a) for a in walsh_sample()]))
            self.assertEqual(ic.load_window(path).minimum_period(), 4)


if __name__ == '__main__':
    unittest.main()
