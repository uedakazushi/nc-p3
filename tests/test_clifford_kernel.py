from pathlib import Path
import sys
import unittest

from sympy import Matrix, SparseMatrix, Symbol

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from clifford_kernel import (  # noqa: E402
    Check, check, differential, end_dimension, points, relations,
)


class TestCliffordKernel(unittest.TestCase):
    def test_two_orders(self):
        for m, j in [(1, 2), (2, 1), (3, 1), (2, 2)]:
            first = check(m, j)
            self.assertEqual(first, Check(m, j, (m*(j+1), m*j), m, 0, m*(2*j+1)**2))
            self.assertEqual(check(m, j, True).vertices, first.vertices[::-1])
            self.assertEqual(check(m, j, True).ext1, 0)

    def test_single_vertex(self):
        # The full Jordan block is rigid over C[z]/z^m. Its semisimple
        # reduction has a larger endomorphism ring if m>1.
        for m in (1, 2, 5, 10):
            self.assertEqual(check(m, 0), Check(m, 0, (m, 0), m, 0, m))
            loops = list(points(m, 0))
            loops[0] = loops[0]*0
            self.assertEqual(end_dimension(loops), m*m)

    def test_linearization(self):
        t = Symbol("t")
        for swap in (False, True):
            matrices = points(2, 1, swap)
            directions = [SparseMatrix(a.rows, a.cols, lambda i, j: 7*i-3*j+k)
                          for k, a in enumerate(matrices)]
            moved = [a+t*b for a, b in zip(matrices, directions)]
            linear = Matrix([z.expand().coeff(t) for a in relations(2, moved) for z in a])
            self.assertTrue(any(linear))
            vector = Matrix([z for a in directions for z in a])
            self.assertEqual(differential(2, matrices).to_Matrix()*vector, linear)

    def test_invalid(self):
        with self.assertRaises(ValueError):
            points(0, 2)
        with self.assertRaises(ValueError):
            points(1, -1)


if __name__ == "__main__":
    unittest.main()
