"""Geometric tests for arbitrary bare six-planes in the stable pure-square chart."""
from importlib.util import find_spec
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
HAS_FLINT = find_spec('flint') is not None
if HAS_FLINT:
    from sympy import Matrix, Rational, diag, eye, kronecker_product
    from sklyanin_edge import Outside, _operator, _syzygies, recognize
    from verify_sklyanin_edge import discriminant, near, standard


@unittest.skipUnless(HAS_FLINT, 'requires python-flint')
class SklyaninEdgeTests(unittest.TestCase):
    def test_ordinary(self):
        r = standard()
        data = recognize(r)
        self.assertEqual((data.opposite_rank, data.four_torsion), (8, False))
        self.assertEqual(discriminant(data), 16)
        self.assertEqual(data.graph.shape, (8, 16))
        self.assertEqual(data.equation, Matrix([[0, 0, 1], [-21, 24, -5], [1, 0, 0]]))
        self.assertIsNone(data.extension)
        near(r, data)

    def test_order_four_after_change_of_frame(self):
        a, b = eye(4), eye(4)
        a[0, 1], b[1, 3] = 2, 3
        r = standard(1, -1, 2)*kronecker_product(a, b).T
        data = recognize(r)
        self.assertEqual((data.opposite_rank, data.four_torsion), (6, True))
        self.assertEqual(data.equation.rank(), 2)
        k = data.graph*kronecker_product(eye(4), data.extension.T)
        self.assertTrue(all(k.col_join(eye(16)[i, :]-eye(16)[4*i, :]).rank() == 8
                            for i in (1, 2, 3)))

    def test_nonmember_and_input_checks(self):
        for r in (standard(1, 2, 3), eye(16)[:6, :]):
            with self.assertRaises(Outside):
                recognize(r)
        for r in (eye(6), 0*standard()):
            with self.assertRaisesRegex(ValueError, 'rank 6'):
                recognize(r)

    def test_determinant_and_vertex_operators(self):
        with self.assertRaisesRegex(Outside, 'singular pencil'):
            _operator(diag(1, 1, 0, 0), diag(0, 0, 1, 0))
        with self.assertRaisesRegex(Outside, 'multiple root'):
            _operator(eye(4), diag(1, 1, 2, 3))
        d = _operator(diag(0, 1, 2, 3), eye(4))
        self.assertEqual(d, diag(1, Rational(1, 2), Rational(1, 3), Rational(1, 4)))

    def test_sparse_free_indices(self):
        self.assertEqual(_syzygies([{3: 1}, {3: 2}, {1: 1}, {1: -7}], 5),
                         [[-2, 1, 0, 0], [0, 0, 7, 1]])
