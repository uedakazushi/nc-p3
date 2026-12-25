import sys
from pathlib import Path
import unittest
import sympy as sp
from flint import nmod_mat

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
import cubic_luroth_trace_form as f


class PeriodTrace(unittest.TestCase):
    def test_example(self):
        self.assertEqual(f.matrices(), [[55, 11, 63, 12, 76, 37, 49, 14, 66, 80],
                                        [10, 44, 10, 58, 22, 54, 73, 41, 81, 99],
                                        [4, 38, 55, 32, 36, 16, 89, 4, 46, 92]])
        self.assertEqual(nmod_mat(f.matrices(), f.P).rank(), 3)
        self.assertTrue(f.smooth(f.quartic(), f.U))
        self.assertTrue(f.branch_ratio())

    def test_evaluation(self):
        for t in (2, 3, 7):
            g = sp.kronecker_product(sp.Matrix([[1, t], [t, t*t]]), f.trace(t))
            self.assertEqual(f.tangent([t**i for i in range(5)]) % f.P, g % f.P)

    def test_five_directions(self):
        a = [[int(c) for c in f.tangent(row)] for row in sp.eye(5).tolist()]
        self.assertEqual(nmod_mat(a, f.P).rank(), 5)


if __name__ == '__main__':
    unittest.main()
