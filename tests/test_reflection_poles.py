"""Quartic identities and a small-group check on all three frames."""

import sys
import unittest
from collections import Counter
from itertools import combinations, permutations, product
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from reflection_pencil_groups import generated, multiply
from reflection_poles import (
    boundary, check_boundary, check_quartic, division_discriminant, elem,
    igusa, polar, reflection, segre, signed_sums, stratum,
)
from reflection_spin import EVEN, TYPES, restrict
from reflection_triality import OPPOSITE, SHORT, WEYL, line_action, order


class PoleTest(unittest.TestCase):
    def test_identities(self):
        check_quartic()
        self.assertEqual(sp.degree(division_discriminant(), sp.Symbol('t')), 6)

    def test_duality(self):
        check_boundary()
        a = (1, 2, 4, 9)
        z = igusa(a)
        u = segre(z)
        self.assertEqual(stratum(a), 'genus 2')
        self.assertTrue(all(x+y for x, y in combinations(u, 2)))
        self.assertEqual(sum(u), 0)
        self.assertEqual(sum(v**3 for v in u), 0)
        self.assertEqual(polar(u), tuple(boundary(z)*t for t in z))
        self.assertEqual(segre(polar(u)), tuple(4*elem(u, 5)*v for v in u))

    def test_boundary(self):
        self.assertEqual(stratum((1, 2, 4, 8)), 'two elliptic curves')
        self.assertEqual(stratum((1, sp.I, 2, 2*sp.I)), 'one elliptic curve')
        b = sp.symbols('b:3')
        y = igusa(tuple(sp.sqrt(v) for v in (*b, -sum(b))))
        delta = sp.prod(y[:3])-sp.prod(y[3:])
        self.assertEqual(sp.expand(delta-1728*sp.prod(
            (x+y)**2 for x, y in combinations(b, 2))), 0)

    def test_product(self):
        a = (1, 2, 4, 8)
        x, y, z, *labels = igusa(a)
        self.assertNotIn(0, signed_sums(a))
        self.assertEqual(len({x, y, z}), 3)
        self.assertNotEqual(sum(labels), 0)
        self.assertEqual(igusa(reflection(a)), (z, y, x, *labels))
        self.assertEqual(igusa(reflection((-1, 2, 4, 8))), (y, z, x, *labels))
        for p in permutations(range(4)):
            b = tuple(a[i] for i in p)
            self.assertEqual(igusa(b)[3:], tuple(labels[(p[0] ^ i)-1] for i in p[1:]))

    def test_orbit(self):
        a = (2, 3, 7, 19)
        x, y, z, *labels = igusa(a)
        images = {igusa(tuple(t*e for t, e in zip(b, signs)))
                  for b in permutations(a)
                  for signs in product((-1, 1), repeat=4)}
        self.assertEqual(len(images), 12)
        self.assertEqual(sum(p[:3] == (x, y, z) for p in images), 6)
        fibres = Counter()
        for g in WEYL:
            # Twice the image suffices, as the six forms all have degree four.
            b = tuple(sum(a[i]*SHORT[g[i]][k] for i in range(4)) for k in range(4))
            image = igusa(b)
            self.assertTrue(all(v % 16 == 0 for v in image))
            fibres[tuple(v//16 for v in image)] += 1
        self.assertEqual(fibres, {p+q: 32 for p in permutations((x, y, z))
                                  for q in permutations(labels)})

    def test_exception(self):
        for a in set(permutations((sp.sqrt(-3), 1, 1, 1))):
            x, y, z, *labels = igusa(a)
            self.assertEqual(labels, [0, 0, 0])
            self.assertEqual(len({x, y, z}), 3)
            self.assertEqual(sp.expand(x*x+y*y+z*z), 0)

    def test_three_cycles(self):
        # Infinity has inertia -1, the other three values have positive cycles.
        valid = {p for p in EVEN if TYPES.get(p) in ('Q', 'Lj', 'Lk')}
        found = set()
        for a, b in product(valid, repeat=2):
            c = multiply(OPPOSITE, multiply(a, b))
            if c not in valid:
                continue
            group = generated((a, b, OPPOSITE))
            if any(len({p[k] for p in group}) != 8 for k in (0, 8, 16)):
                continue
            self.assertEqual(len({p[:4] for p in map(line_action, group)}), 12)
            found.add((len(group), tuple(sorted(TYPES[p] for p in (a, b, c))),
                       sum(order(p) == 4 for p in group)))
        self.assertEqual(found, {(24, ('Q', 'Q', 'Q'), 6)})

    def test_reflections(self):
        flips = [p for p in EVEN if TYPES.get(p) == 'P']
        types = {TYPES[multiply(a, b)] for a, b in combinations(flips, 2)
                 if all(i != j for i, j in enumerate(
                    restrict(line_action(multiply(a, b)), 0)))}
        self.assertEqual(types, {'Lj', 'Lk'})


if __name__ == '__main__':
    unittest.main()
