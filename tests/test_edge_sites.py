"""Linear sections, collisions, and local structure of point pairs."""
from importlib.util import find_spec
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
HAS_FLINT = find_spec('flint') is not None
if HAS_FLINT:
    from edge_sites import Section, describe, fmpq_mat, fmpq_poly, local_layers, section, sp, support
    from verify_edge_sites import (check_pair, columns, examples, plane_slice, relations,
                                   single_site, walsh_sample)


@unittest.skipUnless(HAS_FLINT, 'requires python-flint')
class EdgeSiteTests(unittest.TestCase):
    def test_empty_line_then_finite_plane(self):
        r = plane_slice()
        self.assertIsNone(section(r, finite_only=True))
        s = section(r)
        self.assertEqual(s.basis, sp.eye(4)[:, :3])
        self.assertEqual(s.length, 6)
        self.assertFalse(s.entire_finite_edge)

    def test_line_through_quadric(self):
        r = dict(examples())['quadric']
        d = support(section(r))
        self.assertEqual(d.section.basis.cols, 2)
        self.assertEqual(d.section.length, 2)
        self.assertEqual(d.modulus.degree(), 2)

    def test_repeated_root_and_nilpotent_separator(self):
        for r, expected in [(single_site(), [1, 3, 3, 2, 2, 2, 2, 1, 1, 1, 1, 1]),
                            (dict(examples())['thick plane'], [1, 1, 1])]:
            d = support(section(r))
            part, = d.factors()
            self.assertEqual(part[0].degree(), 1)
            self.assertEqual(local_layers(d, *part), expected)
        r = relations(-4)
        d = support(section(r))
        result = describe(r, d, hilbert=True)
        self.assertEqual(check_pair(r, d, result['chosen']).degree(), 10)
        self.assertEqual(result['local_hilbert_functions'], [[1, 1]])
        self.assertNotIn('transport_input', result)

    def test_two_primary_spaces(self):
        # The separator acts by a single Jordan block on each summand.
        # Without h(T), the other four differences alone can all vanish.
        s = Section(sp.eye(4), 0, [
            fmpq_mat([[int(i == j) for j in range(5)] for i in range(5)]),
            fmpq_mat([[0, 1, 0, 0, 0], [0, 0, 0, 0, 0], [0, 0, 1, 1, 0],
                      [0, 0, 0, 1, 1], [0, 0, 0, 0, 1]]),
            fmpq_mat(5, 5), fmpq_mat(5, 5)])
        d = support(s)
        self.assertEqual(sorted(local_layers(d, *z) for z in d.factors()), [[1, 1], [1, 1, 1]])
        self.assertEqual(d.normalized_first()[1], fmpq_poly([-1, 1]))

    def test_collisions(self):
        r = columns(walsh_sample().columnspace()).T
        d = support(section(r))
        self.assertEqual((d.section.linear, d.separator), (1, 2))
        info = describe(r, d, all_pairs=True)
        self.assertEqual([check_pair(r, d, p).degree() for p in info['pairs']], [2, 2, 16])

    def test_invalid_graph(self):
        for r in [sp.zeros(6, 16), sp.eye(16)[:6, :], sp.eye(16)[:6, :]*sp.sqrt(2)]:
            with self.assertRaises(ValueError):
                section(r)
