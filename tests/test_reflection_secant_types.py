"""Check the E6 root computation and the exceptional separation at order two."""
from itertools import combinations, product
import unittest

from computations import reflection_secant_types as e6


class SecantTypes(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.reps = list(e6.subsystems())
        cls.marks = e6.markings()

    def test_reflections(self):
        self.assertEqual(len(set(e6.roots)), 36)
        for r, g in zip(e6.roots, e6.action):
            self.assertEqual(e6.prod(r, r), 2)
            self.assertEqual(tuple(g[i] for i in g), tuple(range(36)))
            for k, s in enumerate(e6.roots):
                # Check the canonical orthogonal hyperplane before pairing.
                self.assertEqual(sum(s[1:]), 3*s[0])
                if e6.prod(r, s) == 0:
                    self.assertEqual(g[k], k)

    def test_closure(self):
        self.assertEqual(len(self.reps), 21)
        self.assertEqual(sum(n for _, n in self.reps), 5079)
        names = set()
        for S, _ in self.reps:
            self.assertNotIn(e6.diagram(S), names)
            names.add(e6.diagram(S))
            for i in S:
                self.assertEqual(e6.transform(e6.action[i], S), S)

    def test_distinguished_roots(self):
        self.assertEqual(set(self.marks), set(range(36)))
        for i, g in self.marks.items():
            self.assertEqual(g[i], 35)
            perp = {g[j] for j in range(36)
                    if not e6.prod(e6.roots[i], e6.roots[j])}
            self.assertEqual(perp, set(range(15)))

    def test_multiplicity_and_pair_obstruction(self):
        fails = []
        for S, _ in self.reps:
            for g in self.marks.values():
                U = e6.transform(g, S)
                groups = e6.group_sizes(U)
                for block in groups:
                    for i, j in combinations(block, 2):
                        self.assertIn(e6.pairs.index((i, j)), U)
                if sorted(map(len, groups)) == [2, 2, 2] and 35 in U:
                    tests = {e6.roots.index(e6.vector(1, t)) in U for t in product(*groups)}
                    self.assertEqual(len(tests), 1)
                if e6.first_order(U) != max(2, *map(len, groups)):
                    fails.append(e6.diagram(S))
        self.assertEqual(fails, ['D4'] * 12)

    def test_complete_table(self):
        def row(d):
            if d.startswith('E6'):
                return {6: 36}
            if d.startswith('D5'):
                return {4: 20, 5: 16}
            if d.startswith('D4'):
                return {3: 12, 4: 24}
            if d.startswith('A5'):
                return {3: 20, 4: 15, 6: 1}
            if d.startswith('A4'):
                return {3: 30, 4: 5, 5: 1}
            if d.startswith('A3'):
                return {2: 18, 3: 16, 4: 2}
            if d.count('A2') >= 2:
                return {2: 27, 3: 9}
            if d.startswith('A2'):
                return {2: 30, 3: 6}
            return {2: 36}

        for name, _, actual in e6.summary():
            self.assertEqual(row(name), actual)


if __name__ == '__main__':
    unittest.main()
