"""Curvilinear Geiser choices and the two-plane spectral construction."""

from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from ade_geiser import (LINES, PAIR, REFLECTIONS, ROOTS, adjoin, deck, dominant,
                        enumeration, reflect, simple, systems, table_row)
from nodal_geiser import enumeration as nodal
from plane_geiser import X, L, branch, coords, dual


class AdeGeiserTests(unittest.TestCase):
    def test_types_and_allowable_rows(self):
        stats = enumeration()
        self.assertEqual(len(stats), 47)
        self.assertEqual(sum(row.total > 0 for row in stats), 39)
        self.assertEqual(sum(row.orbit_size for row in stats), 107911)
        self.assertEqual(sum(row.lines > 4 for row in stats), 1)
        p = Path(__file__).resolve().parents[1]/"sections/plane_ade_count.tex"
        actual = [line.replace('$', '') for line in p.read_text().splitlines()
                  if line.startswith('$') and line.count(' & ') == 5]
        self.assertEqual(actual, [table_row(r) for r in stats if r.lines <= 4])

    def test_nodal_part(self):
        reduced = {(len(r.types), r.lines): (r.orbit_size, dict(r.histogram).get((), 0))
                   for r in enumeration() if set(r.types) <= {'A1'} and r.lines <= 4}
        self.assertEqual(reduced, nodal())
        node = next(r for r in enumeration() if r.types == ('A1',))
        self.assertEqual(node.histogram, (((), 80), ((2,), 96)))
        self.assertEqual((node.total, node.weight), (176, 256))

    def test_root_generation_and_deck(self):
        for frame, _ in systems():
            collected = ()
            for i in simple(frame):
                collected = adjoin(collected, i)
            self.assertEqual(collected, frame)
            for i in frame:
                self.assertEqual({REFLECTIONS[i][j] for j in frame}, set(frame))
        self.assertEqual(len(LINES), 576)
        self.assertEqual(len(PAIR), len(LINES))

    def test_smoothing_by_orbits(self):
        for (frame, _), r in zip(systems(), enumeration()):
            if r.lines > 4:
                continue
            diagram = simple(frame)
            admissible = {v for v in LINES if all(abs(PAIR[v][i]) <= 1 for i in frame)}
            self.assertEqual(len(admissible), 2*r.weight)
            # Enumerate the Weyl orbits without the factorial formula.
            centers = set()
            while admissible:
                first = min(admissible)
                start = dominant(first, diagram)
                queue = [start]
                seen = set(queue)
                for v in queue:
                    for i in diagram:
                        y = reflect(v, ROOTS[i])
                        if y not in seen:
                            queue.append(y)
                            seen.add(y)
                self.assertTrue(seen <= admissible)
                self.assertNotIn(deck(start, diagram), seen)
                admissible -= seen
                centers.add(start)
            self.assertEqual(len(centers), 2*r.total)

    def test_spectral_chart(self):
        x, y, z = coords
        a, b, c = dual
        u, v = sp.symbols('u v')
        # On c=1 the line is z=-ax-by. Its ordered fiber coordinates are x,y.
        for f in [(y*y, z*z, x*x), (x*x, y*y, x*y), (0, x*z, x*y),
                  (0, 0, x*x), (0, 0, x*y)]:
            q = L.dot(sp.Matrix(f)).subs(c, 1).subs(z, -a*x-b*y).expand()
            m = sp.hessian(q, (x, y))/2
            phi = sp.Matrix([[m[0, 1], -m[0, 0]], [m[1, 1], -m[0, 1]]])
            xrow = sp.Matrix([[u, v]])
            s = sp.Matrix.vstack(xrow, xrow*phi).det()
            self.assertEqual((s+q.subs({x: u, y: v})).expand(), 0)
            self.assertTrue((phi**2+m.det()*sp.eye(2)).applyfunc(sp.expand).is_zero_matrix)
            if sp.gcd_list(list(X.cross(sp.Matrix(f)))) == 1:
                # The global discriminant is defined up to a single scalar.
                p = sp.Poly(m.det(), a, b)
                w = sp.Poly(branch(f).subs(c, 1), a, b)
                self.assertEqual(p.monic(), w.monic())


if __name__ == "__main__":
    unittest.main()
