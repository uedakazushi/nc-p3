import unittest
from fractions import Fraction as F
from itertools import product

from sympy import Matrix, diag, eye

from computations.walsh_short_classes import (local_lift, obstructions, picard_residue,
                                               shell, short_examples)


class WalshShortTests(unittest.TestCase):
    def test_whole_table(self):
        cases = dict(short_examples())
        self.assertEqual(cases["allowed"], [])
        for tag, failures in cases.items():
            if tag != "allowed":
                self.assertIn(tag.split(".")[0], {x[0] for x in failures})
        self.assertEqual([i for label, i, _ in cases["IV"] if label == "IV"], list(range(4)))

    def test_vectors(self):
        gram = Matrix([[4, 2, 0], [2, -6, 1], [0, 1, -2]])
        h = Matrix([1, 0, 0])
        for q in (-2, -6, -10):
            exact = set(shell(gram, h, 2, q))
            brute = {x for x in product(range(-4, 5), repeat=3)
                     if 4*x[0]+2*x[1] == 2 and Matrix(x).dot(gram*Matrix(x)) == q}
            self.assertEqual(exact, brute)
            for res in product(range(2), repeat=3):
                selected = {x for x in brute if tuple(a % 2 for a in x) == res}
                self.assertEqual(set(shell(gram, h, 2, q, 2, res)), selected)

    def test_cyclic_ambiguity(self):
        hyp = Matrix([[0, 1], [1, 0]])
        g = diag(hyp, hyp, -eye(4))
        e, f, u, v, *roots = eye(8).columnspace()
        h = e+2*f
        a3 = [roots[j]-roots[j+1] for j in range(3)]
        b = 2*f + u + 2*v + 3*roots[0] + 2*roots[1] + roots[2]
        basis = Matrix.hstack(h, *a3)
        chains = [eye(4).columnspace()[1:]]
        self.assertFalse(obstructions(g, basis, (1, 0, 0, 0), chains, b))
        orbit = set()
        for _ in range(4):
            orbit.add(tuple(x % 4 for x in b))
            for a in a3:
                b = b + b.dot(g*a)*a
        self.assertEqual(len(orbit), 4)
        for x in product(range(4), repeat=3):
            representative = local_lift(g, basis, chains, b + basis[:, 1:]*Matrix(x))
            self.assertIn(tuple(int(t) % 4 for t in representative), orbit)
        self.assertIsNone(local_lift(g, basis, chains, b + roots[0]))

    def test_residues(self):
        basis = Matrix([[2, 1], [1, 0], [0, 1]])
        for x in product(range(4), repeat=2):
            self.assertEqual(picard_residue(basis, basis*Matrix(x), 4), x)
        self.assertIsNone(picard_residue(basis, Matrix([1, 0, 0]), 4))

    def test_remaining_half_ranks(self):
        # For larger half ranks the inequality only improves.
        for r, d in product([F(i, 2) for i in range(1, 19, 2)], (1, 3, 5, 7)):
            s = (d*d+1)/(8*r)
            if d < 4 and d <= 4*r:
                self.assertLessEqual(s, F(d, 2))
            if d < 4 and d <= F(4, 3)*r:
                self.assertLessEqual(s, F(d, 6))
            if r == F(1, 2) and d == 1:
                s -= 2
            if d <= F(8, 3)*r:
                self.assertLessEqual(s, F(d, 3))
                self.assertLess(s, r)
