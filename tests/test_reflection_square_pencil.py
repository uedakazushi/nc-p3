from collections import Counter
from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from reflection_square_pencil import determinant_difference, fibre


class ReflectionSquarePencil(unittest.TestCase):
    def test_symbolic(self):
        self.assertEqual(determinant_difference(), 0)

    def test_etale(self):
        data = fibre()
        self.assertEqual(len(data), 8)
        for target, jac, _ in data.values():
            self.assertEqual(target, (5, 5, 5))
            self.assertNotEqual(jac, 0)

    def test_pairs(self):
        data = fibre()
        self.assertEqual(Counter(r[-1] for r in data.values()),
                         Counter({12: 2, **{6+sp.Rational(5*(6+8*i), 13): 2
                                            for i in (1, 2, 3)}}))
        for p, value in data.items():
            self.assertEqual(value[-1], data[tuple(-t for t in p)][-1])
