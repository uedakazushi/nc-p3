"""Closed parameter chart, cone coordinates, branch scroll and elliptic tail."""

import sys
import unittest
from pathlib import Path

from sympy import Rational as Q

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from negative_elliptic_limits import (
    check_cone, check_isogeny, check_reduction, check_scroll, corner, inverse)


class LimitTests(unittest.TestCase):
    def test_reduction(self):
        check_reduction()
        self.assertEqual([corner(0, b) for b in (0, 1, Q(1, 2), 2)], [1, 1, 0, 9])
        self.assertEqual(corner(1, 1), (0, 0))
        with self.assertRaises(ValueError):
            inverse(0, Q(1, 64))

    def test_two_nodes_on_tail_chart(self):
        for alpha in (Q(1, 2), Q(-1, 4), 1):
            for k in (0, 1, 3):
                beta = alpha+k
                a, h = corner(alpha, beta)
                self.assertEqual(a/(a+h-Q(1, 64)), k)
                self.assertEqual(inverse(a, h), (alpha, beta))

    def test_contact_isogeny(self):
        check_isogeny()

    def test_cone_and_involutions(self):
        check_cone()

    def test_scroll(self):
        check_scroll()


if __name__ == '__main__':
    unittest.main()
