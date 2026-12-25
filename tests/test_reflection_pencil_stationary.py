from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from reflection_pencil_stationary import t, example, roots, fermat


class ReflectionPencilStationary(unittest.TestCase):
    def test_loss(self):
        lm, p, rank = example()
        self.assertEqual(set(lm), {(0, 3, 0), (0, 2, 1), (0, 0, 3),
                                   (2, 0, 0), (1, 1, 0), (1, 0, 1)})
        self.assertEqual(sp.expand(p-t**6*(t**2-sp.Rational(1, 432))), 0)
        self.assertEqual(rank, 2)

    def test_sharp(self):
        self.assertEqual(roots(), (32, 6, 40))

    def test_split(self):
        u, v = sp.symbols('u v')
        self.assertEqual(sp.expand(fermat()-4096*(u*v)**4*(u*u-v*v)**2), 0)
