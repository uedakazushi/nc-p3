"""Known, moving and invalid marks on a single ordered relation space."""
from importlib.util import find_spec
from pathlib import Path
import shutil
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
HAS_FLINT = find_spec('flint') is not None
if HAS_FLINT:
    from edge_transport import Matrix, Outside, _small_rational, chart, eye, pencil, sp, transport
    from indexed_comparison import ASWindow
    from marked_edge_completion import recover
    from verify_edge_transport import forward, single_site, tangent_rank
    from verify_marked_edge_completion import examples


@unittest.skipUnless(HAS_FLINT, 'requires python-flint')
class EdgeTransportTests(unittest.TestCase):
    def test_nonreduced(self):
        r = single_site()
        p = eye(4)[0, :]
        data = pencil(r, p)
        self.assertEqual(data.at(p).rank(), 47)
        self.assertEqual(tangent_rank(data.ev), 0)
        self.assertEqual(tangent_rank(data.lin), 3)

    def test_point_outside_projection(self):
        r = next(examples())[1]
        with self.assertRaises(ValueError):
            pencil(r, Matrix([[1, 2, 3, 4]]))
        with self.assertRaises(ValueError):
            pencil(r, Matrix.zeros(1, 4))

    def test_moving_pair(self):
        r = list(examples())[-1][1]
        c = Matrix([[1, 1, 0, 0]])
        self.assertIsNone(recover(r, Matrix([[2, 1, 0, 0]])))
        w = recover(r, Matrix([[1, 2, 0, 0]]), second_point=c)
        self.assertIsNotNone(w)
        self.assertEqual(forward(w, c), Matrix([[1, 2, 0, 0]]))
        other = recover(r, eye(4)[0, :])
        with patch('indexed_comparison._geometric_test', side_effect=AssertionError):
            self.assertEqual(ASWindow(w).minimum_period(), 1)
            self.assertTrue(ASWindow(w).isomorphic(ASWindow(other)))

    def test_finite_rejection(self):
        r = next(examples())[1]
        r[0, 7] += 3
        with self.assertRaisesRegex(Outside, 'non-fixed'):
            transport(r, eye(4)[0, :])

    def test_rational_trial(self):
        p = 65521
        for x in (0, 1, -1, sp.Rational(2, 17), sp.Rational(-161, 103)):
            self.assertEqual(_small_rational(int(sp.numer(x))*pow(int(sp.denom(x)), -1, p), p), x)

    @unittest.skipUnless(shutil.which('Singular'), 'requires Singular')
    def test_rational_fallback(self):
        r = list(examples())[-1][1]
        c = Matrix([[1, 1, 0, 0]])
        # All prime-field trials give a point on X that fails the QQ pencil.
        def unlucky(data, i, prime=0):
            return eye(4)[i, :] if prime else chart(data, i)
        with patch('edge_transport.chart', side_effect=unlucky):
            first, w = transport(r, c)
        self.assertEqual(first, Matrix([[1, 2, 0, 0]]))
        self.assertEqual(first, forward(w, c))
