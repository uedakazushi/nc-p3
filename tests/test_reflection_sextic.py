"""Root lattice, braid-orbit counts, and the coefficient map at double roots."""

import sys
import unittest
from collections import Counter
from itertools import product
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from reflection_hurwitz import actions
from reflection_resolvent import branch_orbits
from reflection_sextic import dot, glue, hexagon, incidence, roots, table, vector


class SexticSurface(unittest.TestCase):
    def test_lattice(self):
        self.assertTrue(all(sum(i*j for i, j in zip(u, v)) % 3 == 0
                            for u, v in product(glue(), repeat=2)))
        self.assertEqual(len(roots()), 240)
        self.assertEqual(Counter(dot(r, r) for r in roots()), {2: 240})
        self.assertEqual(sp.Matrix(roots()).rank(), 8)
        self.assertTrue(all(hexagon(r) <= set(roots()) for r in roots()))

    def test_coinvariants(self):
        vectors = Counter(vector(r) for r in roots())
        self.assertEqual(Counter(vectors.values()), {3: 80})
        self.assertNotIn((0,)*240, vectors)
        data = sp.Matrix(list(vectors)).to_DM().convert_to(sp.GF(3))
        self.assertEqual(data.rank(), 4)
        self.assertEqual(len({tuple(sorted(set(map(vector, hexagon(r))))) for r in roots()}), 40)

    def test_lines(self):
        nbr, planes = incidence()
        self.assertEqual([len(n) for n in nbr], [12]*40)
        self.assertEqual(len(planes), 40)
        self.assertEqual(Counter(x for q in planes for x in q), {i: 4 for i in range(40)})
        self.assertEqual(table(), [(240,), (72, 54), (12, 36, 12), (6, 0, 18, 2)])

    def test_collisions_by_braids(self):
        gens = actions()[0][::2]
        triples = branch_orbits(3, 0)
        for k, row in enumerate(table()):
            todo = set(range(40))
            totals = Counter()
            while todo:
                i = min(todo)
                orbit, queue = {i}, [i]
                for x in queue:
                    for p in gens[:k]:
                        if p[x] not in orbit:
                            orbit.add(p[x])
                            queue.append(p[x])
                todo.difference_update(orbit)
                seq = triples[i]
                if any(seq[h] == seq[h+1] and len(set(seq[:h]+seq[h+2:])) == 1
                       for h in range(0, 2*k, 2)):
                    self.assertEqual(len(orbit), 1)
                    continue
                a = sum(seq[h] != seq[h+1] for h in range(0, 2*k, 2))
                self.assertEqual(len(orbit), 3**a // (3 if k == a == 3 else 1))
                totals[a] += 2 if k == a == 3 else 6
            self.assertEqual(tuple(totals[i] for i in range(k+1)), row)

    def test_two_contractions(self):
        s, z, w, c, f = sp.symbols('s z w c f')
        g = s*w**2+2*c*w+(c**2-f)/s
        x, y = -s*z, s*(c+s*w)
        self.assertEqual(sp.expand(y**2-x**3-s**2*f-s**3*(z**3+g)), 0)
        t = sp.Symbol('t')
        # On s=1 the two tangents at the node meet the cubic with order three.
        nodal = g.subs({s: 1, c: t**2, f: t**4-t**2})
        for b in [sp.I, -sp.I]:
            self.assertEqual(sp.expand(nodal.subs(w, b*t)), 2*b*t**3)
        pair = g.subs({s: 1, c: t**2, f: (t**2-1)**2})
        self.assertEqual(sp.expand(pair.subs(w, -1)), 0)
        for b in [-1, 1]:
            self.assertEqual(sp.expand(pair.subs(w, 3-4*b*t)+8*b*(t-b)**3), 0)

    def test_differential(self):
        t = sp.Symbol('t')
        for a in range(4):
            b = t*(t-1)*(t-2)
            u = [(t+1)**2, t*(t+1), t*(t-1), 0][a]
            cols = [3*u**2*t**i for i in range(3)]+[2*b*t**i for i in range(4)]
            diff = sp.Matrix([[sp.expand(g).coeff(t, i) for g in cols] for i in range(7)])
            self.assertEqual(diff.rank(), 7-a)
            for j in range(a):
                row = [j**i for i in range(3)]+[
                    -j**i*sp.diff(u, t).subs(t, j)/sp.diff(b, t).subs(t, j)
                    for i in range(4)]
                diff = diff.col_join(sp.Matrix([row]))
            self.assertEqual(diff.rank(), 7)


if __name__ == '__main__':
    unittest.main()
