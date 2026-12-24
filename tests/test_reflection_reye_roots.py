"""Exhaustive residue and incidence checks, including the four exceptional cases."""

import sys
import unittest
from itertools import combinations
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from reflection_reye_roots import analyze, incidence_key, models, pair, word


def five_letter_triples():
    points = list(combinations(range(5), 2))
    return [word(points.index(p) for p in combinations(t, 2))
            for t in combinations(range(5), 3)]


def expected_profiles():
    """Triple representatives, frame counts and Weyl orbit counts in the table."""
    data = [
        ('A1', '', 13056, 13056),
        ('A2', '012', 13056, 13056),
        ('A3', '012 034', 6912, 3456),
        ('A3', '012 345', 3840, 1920),
        ('A4', '012 034 156', 6480, 1080),
        ('A4', '012 345 678', 240, 40),
        ('A5', '012 034 156 278', 720, 30),
        ('A5', '012 034 156 357', 2160, 90),
        ('A6', '012 034 156 357 278', 720, 6),
        ('A7+', '012 034 156 357 468 278', 720, 1),
        ('D4', '012 034 135 245', 2560, 320),
        ('D4', '012 034 056 789', 5120, 640),
        ('D5', '012 034 056 137 247 789', 2880, 60),
    ]
    rows = [(name, [word(map(int, s)) for s in code.split()], b, n)
            for name, code, b, n in data]
    rows.append(('E6', five_letter_triples(), 720, 1))
    return {(name, incidence_key(triples)): (b, n) for name, triples, b, n in rows}


class ReyeRootTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = list(analyze())

    def test_all_profiles(self):
        found = {}
        for name, _, kinds, counts in self.data:
            for (degree, size), n in counts.items():
                self.assertNotIn((name, kinds[degree]), found)
                found[name, kinds[degree]] = (size*n, n)
        self.assertEqual(len(found), 14)
        self.assertEqual(found, expected_profiles())

    def test_empty(self):
        self.assertEqual([n for n, _, _, c in self.data if not c], ['A7', 'D6', 'D7'])

    def test_distinct_columns(self):
        for name, _, kinds, counts in self.data:
            if name in ('E6', 'A7+'):
                self.assertEqual(sum(counts.values()), 1)
                columns, = kinds.values()
                self.assertEqual(len(set(columns)), 10)

    def test_discriminants(self):
        for name, basis in models():
            n = len(basis)
            matrix = sp.Matrix([[2 if i == j else -pair(a, b)
                                 for j, b in enumerate(basis)]
                                for i, a in enumerate(basis)])
            self.assertEqual(matrix.det(), {'A': n+1, 'D': 4, 'E': 3}[name[0]])
            if name == 'E6':
                self.assertEqual(matrix.inv().extract((0, 4), (0, 4)),
                                 sp.Matrix([[4, 2], [2, 4]])/3)

    def test_index_two(self):
        a = sp.eye(8)[:7, :]-sp.eye(8)[1:, :]
        lam = sp.Matrix([[1]*4+[-1]*4])/2
        e = a[:6, :].col_join(-lam)
        self.assertEqual((a*a.T).det(), 8)
        self.assertEqual((e*e.T).det(), 2)
        self.assertEqual((lam*lam.T)[0], 2)
        self.assertTrue(all(c.is_integer for c in a*e.T*(e*e.T).inv()))
        self.assertTrue(all(c % 2 == 0 for c in (a*e.T*(e*e.T).inv())[:, -1]))


if __name__ == '__main__':
    unittest.main()
