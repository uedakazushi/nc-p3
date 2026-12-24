"""One omitted value, from split leaves down to their elliptic boundary."""

from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from interpolation_pencil import evaluate, marks
from pointed_split import (all_changes, missing, project, roots, same_config,
                           split_test, transpose)
from pointed_kernel import coefficients, rank


class SplitTests(unittest.TestCase):
    def test_four_surfaces(self):
        self.assertEqual([split_test(q) for q in roots], [(2, 4)]+3*[(2, 0)])

    def test_elliptic_boundary(self):
        z = [x for x, y in marks(4)]
        for q in roots:
            E = sp.Matrix(evaluate(4, q))
            for i in range(8):
                self.assertEqual(missing(E, z[:i]+z[i+1:], i), z[i])

    def test_odd_leaf(self):
        c = coefficients(4)
        E = sp.Matrix(evaluate(4, roots[2]))
        z = project(E, 5)
        for i in range(8):
            J = [j for j in range(8) if j != i]
            self.assertEqual(rank(c.extract(J, J), z[:i]+z[i+1:]), 2)

    def test_different_bundle(self):
        E = sp.Matrix(evaluate(4, roots[1]))
        z = project(E, 7)
        with self.assertRaisesRegex(ValueError, 'interpolation kernel'):
            missing(sp.Matrix(evaluate(4, roots[2])), z[:-1], 7)

    def test_weyl_changes(self):
        rows = list(all_changes())
        self.assertEqual([n for n, _ in rows], [6, 5, 4, 3, 2, 1, 0])
        self.assertEqual(set().union(*(a for _, a in rows)), set(range(1, 6)))

    def test_transposition(self):
        for q in roots:
            E = sp.Matrix(evaluate(4, q))
            z = project(E, 7)
            w = transpose(E, z)
            self.assertEqual(rank(coefficients(4), w), 2)
            self.assertFalse(same_config(z, w))
            self.assertTrue(same_config(z, transpose(E, w)))

    def test_value_count(self):
        E = sp.Matrix(evaluate(4, None))
        with self.assertRaisesRegex(ValueError, 'all but one'):
            missing(E, [1, 2, 3], 3)


if __name__ == '__main__':
    unittest.main()
