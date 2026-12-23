"""Unmarked positive-dimensional edges and exact recovery after modular trials."""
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
    from sympy import eye
    from edge_completion import complete, graph, positive
    from edge_field import ONE, ZERO, edges_of
    from edge_sites import section, support
    from verify_edge_completion import (anisotropic, check, cyclic, examples, perturbed, unpack,
                                         unpack_point)


@unittest.skipUnless(HAS_FLINT, 'requires python-flint')
class EdgeCompletionTests(unittest.TestCase):
    def test_finite_route(self):
        result = complete(next(examples())[1], window=True)
        self.assertEqual(result['memberships'], ['B'])
        self.assertTrue(result['finite'])
        self.assertEqual(len(result['tensor']), 256)

    def test_bad_shape_and_bad_rank(self):
        with self.assertRaises(ValueError):
            complete(eye(16)[:5, :])
        r = complete(eye(16)[:6, :])
        self.assertFalse(r['geometric_as'])
        self.assertIn('below three', r['failure'])

    def test_fixed_without_singular(self):
        rows = anisotropic()
        with patch('homogeneous_transport.shutil.which', return_value=None):
            result = complete(rows, window=True)
        self.assertEqual(result['modulus'], ['2', '-2', '1'])
        field, top = unpack(result)
        self.assertTrue(all(graph(edge, field) for edge in edges_of(top, field)))
        self.assertFalse(graph([{k: ONE} for k in range(6)], field))
        data = support(section(rows))
        self.assertTrue(check(rows, result, data, data.factors()[0]))

    def test_nonsplit_slice(self):
        rows = cyclic()
        data = support(section(rows))
        self.assertEqual([(q.degree(), e) for q, e in data.factors()], [(2, 1), (4, 1)])
        self.assertTrue(check(rows, complete(rows, window=True), data, data.factors()[0]))

    @unittest.skipUnless(HAS_SINGULAR, 'requires Singular')
    def test_homogeneous_layers(self):
        for name, r in examples():
            if name not in ('thick plane', 'skew 2'):
                continue
            d = support(section(r))
            f = d.factors()[0]
            x = positive(r, d, f, window=True, use_places=False, try_fixed=False)
            self.assertEqual(x['layer'], 5 if name == 'thick plane' else 4)
            self.assertEqual(check(r, x, d, f), name == 'thick plane')

    @unittest.skipUnless(HAS_SINGULAR, 'requires Singular')
    def test_number_field_coordinates(self):
        rows = anisotropic()
        data = support(section(rows))
        result = positive(rows, data, data.factors()[0], use_places=False, try_fixed=False)
        self.assertEqual(result['successor_first'], [['1', '0'], ['-1', '1'], ['0', '0'], ['0', '0']])

    @unittest.skipUnless(HAS_SINGULAR, 'requires Singular')
    def test_bad_lift_retries_exactly(self):
        rows = list(examples())[-1][1]
        trial = ([ONE, ONE, ONE, ZERO], dict(primes=[7]))
        with patch('edge_completion.trials', return_value=[trial]):
            result = complete(rows)
        self.assertEqual(result['test'], 'homogeneous')
        self.assertEqual(unpack_point(result), [ONE, -4*ONE, ZERO, ZERO])

    @unittest.skipUnless(HAS_SINGULAR, 'requires Singular')
    def test_no_successor(self):
        result = complete(perturbed(), use_places=False)
        self.assertFalse(result['geometric_as'])
        self.assertTrue(result['failure'].endswith('EMPTY'))

    def test_missing_binary_is_not_a_negative_decision(self):
        rows = list(examples())[-1][1]
        with patch('homogeneous_transport.shutil.which', return_value=None):
            with self.assertRaisesRegex(RuntimeError, 'Singular'):
                complete(rows, use_places=False)
