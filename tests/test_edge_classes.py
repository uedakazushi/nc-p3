"""Geometric graded quotients, separating moments and marked extensions."""
from importlib.util import find_spec
from pathlib import Path
from shutil import which
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
HAS_FLINT = find_spec('flint') is not None
HAS_SINGULAR = which('Singular') is not None
if HAS_FLINT:
    from flint import fmpq_poly, fmpz_poly
    from edge_classes import _check_image, _families, _recover, _roots, classify
    from edge_comparison import Edge
    from edge_field import ONE, ZERO
    from edge_odd import OddMaps
    from verify_edge_classes import check_nodal, check_traces, exceptional, symmetric
    from verify_edge_completion import anisotropic
    from verify_edge_etale import relations
    from verify_edge_shifts import nodal_edges


@unittest.skipUnless(HAS_FLINT, 'requires python-flint')
class GradedClasses(unittest.TestCase):
    def test_higher_moments_and_denominators(self):
        x = fmpz_poly([0, 1])
        f = (9*x*x-1)*(25*x*x-4)
        p = 41
        roots = _roots(f, p)
        blocks = [[i for i, t in enumerate(roots) if not (a*t*t-b) % p]
                  for a, b in ((9, 1), (25, 4))]
        families = _families(f, blocks, roots, p)
        data = _recover(f, p, roots, blocks, families)
        self.assertEqual(data['weights'], [0, 0, 1])
        self.assertEqual(check_traces(OddMaps(1, fmpq_poly(f)/225, []), data),
                         [(1, 2, (1, 1))]*2)
        with self.assertRaises(ArithmeticError):
            _check_image(x-1, [x-2], x, fmpz_poly([1]))

    def test_twisted_action(self):
        # g=diag(t,1,1,1), h=g^(-1) for t^3=1. All shifts lie in one orbit.
        z = fmpq_poly([0, 1])
        f = z**3-1

        def diagonal(a):
            return [a]+[ONE if i % 5 == 0 else ZERO for i in range(1, 16)]

        def record(a):
            return [[str(x[i]) for i in range(3)] for x in diagonal(a)]

        group = dict(count=3, polynomial=['-1', '0', '0', '1'], left=record(z), right=record(z*z))
        for j in (1, 3):
            shifts = OddMaps(j, f, diagonal(z**(1 if j == 1 else 2)))
            answer = classify(group, shifts)
            self.assertEqual(check_traces(shifts, answer), [(1, 3, (1, 2))])
            self.assertEqual(answer['families'][0]['stabilizer'], 1)
        group['right'] = group['left']
        self.assertEqual(check_traces(shifts, classify(group, shifts)), [(1, 1, (1,)), (2, 1, (2,))])

    def test_empty_and_positive_dimension(self):
        self.assertEqual(Edge(next(nodal_edges())).graded_classes(), dict(count=0, families=[]))
        self.assertIsNone(Edge(anisotropic()).graded_classes(3))
        with self.assertRaises(ArithmeticError):
            classify(None, OddMaps(1, fmpq_poly([0, 1]), []))

    def test_permutations(self):
        self.assertEqual(exceptional(), {
            (1, 1, 1, 1, 1): (1,), (2, 1, 1, 1): (10,), (2, 2, 1): (5, 10),
            (3, 1, 1): (20,), (3, 2): (20,), (4, 1): (5, 5, 20), (5,): (4, 20)})

    @unittest.skipUnless(HAS_SINGULAR, 'requires Singular')
    def test_nodal_quotient(self):
        check_nodal()

    @unittest.skipUnless(HAS_SINGULAR, 'requires Singular')
    def test_affine_quotient(self):
        self.assertEqual(symmetric(relations(-4)), [(1, 1, (1,)), (1, 4, (4,))]+[(1, 5, (5,))]*3)
