import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from walsh_quartic_jacobian import DIGITS, X, counts, lower_rank, matrix


class QuarticJacobianTests(unittest.TestCase):
    def test_multiplication(self):
        a, b, c, d, t = X
        f = a**4+b**4+c**4+d**4
        good = matrix(f+t*(a+b+c+d)**3, 0)
        self.assertEqual(good.shape, (50, 56))
        self.assertEqual(lower_rank(good, DIGITS), [50])
        self.assertEqual(sum(lower_rank(matrix(f+t*a**3, 0), DIGITS)), 40)

    def test_change_of_lift(self):
        a, b, c, d, t = X
        f = a**4+b**4+c**4+d**4
        g = (f+t*(a+b+c+d)**3).subs({a: a-5*t, c: c+2*t})
        self.assertEqual(lower_rank(matrix(g, 0), DIGITS), [50])

    def test_two_step_count(self):
        self.assertEqual(counts(), 274609471488)
        self.assertEqual(counts()//2, 137304735744)
