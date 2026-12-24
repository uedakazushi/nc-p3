"""Root subsystems in E7 and the nonstandard action on six letters."""

from fractions import Fraction
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from reflection_jacobian_quotients import character_orbits, hessian, labels, obstruction, pentads


class QuotientTests(unittest.TestCase):
    def test_e7(self):
        self.assertEqual(character_orbits(), {
            'integral': (63, 62, 7), '3/2': (28, 72, 6), '7/2': (36, 56, 7)})

    def test_hessian(self):
        self.assertEqual(hessian(), (48, Fraction(-8, 3), Fraction(-4, 3)))

    def test_labels(self):
        self.assertEqual(labels(), (15, 6, 10))

    def test_outer_action(self):
        sets, action = pentads()
        self.assertEqual(len(sets), 6)
        self.assertEqual(sorted(action), list(range(6)))
        self.assertEqual(sum(j == i for i, j in enumerate(action)), 0)

    def test_obstruction(self):
        self.assertEqual(obstruction(), (30, 32, 2))


if __name__ == '__main__':
    unittest.main()
