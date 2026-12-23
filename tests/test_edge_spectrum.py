"""Finite comparison by evaluation, including exceptional linear-algebra branches."""
from importlib.util import find_spec
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
HAS_FLINT = find_spec('flint') is not None
if HAS_FLINT:
    from sympy import Matrix, diag, eye, zeros
    from edge_comparison import Edge
    from edge_spectrum import (_choose, _commuting, _evaluate_maps, _generic, _good,
                               _poly, _univariate, Maps, Z)
    from verify_edge_comparison import two_fields
    from verify_edge_completion import examples
    from verify_edge_spectrum import check_pair, twist


@unittest.skipUnless(HAS_FLINT, 'requires python-flint')
class SpectrumTests(unittest.TestCase):
    def test_empty_and_inapplicable(self):
        self.assertEqual(Maps.empty().record(), {'count': 0, 'polynomial': ['1']})
        x = Edge(list(examples())[-2][1])
        self.assertIsNone(x.projective_maps(x))
        self.assertTrue(x.isomorphic(x))
        y = Edge(next(examples())[1])
        self.assertEqual(x.projective_maps(y).count, 0)
        self.assertFalse(x.isomorphic(y))

    def test_generic_evaluation(self):
        # All three initial trials on this pencil are singular.
        kernel = [eye(3)[:, j]*Matrix([[-j, 1]]) for j in range(3)]
        _, e, inv = _choose(kernel)
        self.assertEqual(inv*e, eye(3))
        self.assertIsNone(_generic([diag(1, 0), diag(1, 0)]))
        # The two orientations are different.
        a = [Matrix([[1, 0], [0, 0]]), Matrix([[0, 1], [0, 0]])]
        self.assertIsNone(_choose(a))
        self.assertIsNotNone(_choose([p.T for p in a]))

    def test_noncommuting_restriction_and_unstable_image(self):
        x, y = diag(1, 2, 3), Matrix([[0, 0, 0], [0, 0, 1], [0, 1, 0]])
        u, _ = _commuting([eye(3), x, y], eye(3), eye(3))
        self.assertEqual(u.columnspace(), [eye(3)[:, 0]])
        e = eye(4)[:, :3]
        y = Matrix([[1, 0, 0], [0, 0, 1], [0, 1, 0], [0, 1, 0]])
        u, _ = _commuting([e, y], e, e.T)
        self.assertEqual(u.columnspace(), [eye(3)[:, 0]])

    def test_invalid_jordan_block(self):
        # The determinant acts by the second endomorphism. Its rank is two,
        # but only one of the three generalized directions survives.
        y = Matrix([[1, 0, 0], [0, 0, 1], [0, 0, 0]])
        h = [diag(1, 1, 1, 0), diag(0, 0, 0, 1)]
        u, _ = _good(eye(3), [eye(3), y], h)
        self.assertEqual(u, eye(3)[:, 0])
        kernel = [Matrix.hstack(eye(3)[:, i], y[:, i]) for i in range(3)]
        result = _evaluate_maps(kernel, [eye(4), h[0], h[1]], h)
        self.assertEqual(result.count, 1)
        self.assertEqual((result.left, result.right), (eye(4), eye(4)))
        u, _ = _good(eye(2), [eye(2), y[1:, 1:]], h)
        self.assertEqual(u.cols, 0)

    def test_cyclic_vector_and_quadratic_field(self):
        a = Matrix([[0, 2], [1, 0]])
        f, v, h = _univariate([eye(2), a])
        self.assertEqual(f, _poly((Z-1)**2-2))
        self.assertEqual(h, Matrix([1, Z-1]))
        self.assertTrue(all(_poly(t).rem(f).is_zero for t in a*v-v*(Z-1)))

    @unittest.skipUnless(find_spec('numpy') is not None, 'fast AS recognition requires numpy')
    def test_degree_four_and_no_elimination(self):
        r = two_fields()[0]
        s = twist(2, 3)
        a, b = Edge(r), Edge(s)
        with patch('edge_corner._eliminate', side_effect=AssertionError):
            self.assertTrue(a.isomorphic(b))
            data = a.projective_maps(b)
        f, _, _ = check_pair(r, s, data.record())
        self.assertTrue(f.is_irreducible)
        self.assertEqual(f.degree(), 4)
