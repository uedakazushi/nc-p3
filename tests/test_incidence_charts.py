"""Differentials and constant-edge overlaps in the intersection charts."""
from importlib.util import find_spec
from pathlib import Path
import sys
import unittest

from sympy import zeros

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
if find_spec('flint'):
    import incidence_charts as charts
    from component_charts import edge_ranks
    from verify_incidence_charts import central_rank


@unittest.skipUnless(find_spec('flint'), 'requires python-flint')
class IncidenceChartTests(unittest.TestCase):
    def test_degenerate(self):
        with self.assertRaisesRegex(ValueError, 'independent'):
            charts.window(zeros(16, 6))
        family = next(h for h in charts.polynomial() if h.name == 'LQP')
        with self.assertRaisesRegex(ValueError, 'cubic'):
            charts.window(family.relations.subs(charts.a, 2))
        self.assertEqual(charts.window(family.relations.subs(family.base)).rank(), 6)

    def test_transverse(self):
        family = next(h for h in charts.polynomial() if h.name == 'QP')
        reduced = charts.transverse(family)
        self.assertEqual(list(map(str, reduced.base)), ['v0', 'v7'])
        self.assertEqual(central_rank(reduced.relations.subs(reduced.base)), 6)
        self.assertEqual(edge_ranks(reduced), (29, 31))

    def test_orbit_boundaries(self):
        rows = {h.name: h for h in charts.polynomial()}
        self.assertEqual(len(rows), 32)
        for k, dim in [('R23', 58), ('T23', 57), ('K23', 56), ('D*', 55),
                       ('low', 54)]:
            self.assertEqual(edge_ranks(rows[k]), (dim-30, dim-30))

    def test_triple(self):
        from indexed_comparison import rotate
        from verify_incidence_charts import check_triple

        check_triple()
        family = next(h for h in charts.remaining() if h.name == 'BCW')
        w = charts.window(family.relations.subs(family.base))
        self.assertEqual(tuple(w), rotate(tuple(w), 1))
        self.assertEqual(sum(bool(c) for c in w), 64)

    def test_reflection_and_walsh(self):
        from verify_incidence_charts import check_hesse, check_two_marks

        check_two_marks()
        check_hesse()
        rows = list(charts.remaining())
        self.assertEqual(len({h.name for h in rows}), 11)
        for h in rows:
            if h.name in {'PB', 'PW'}:
                self.assertEqual(central_rank(h.relations.subs(h.base)), 6)
                self.assertEqual(edge_ranks(h), (30, 36))
