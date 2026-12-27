"""Root subsystems, fixed points and octad covers in the elliptic octic cover component O_8."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from reflection_octads import (check_hurwitz, dot, fixed, node_degree, reflect,
                               roots, signatures, subsystems)


class ReflectionOctadTests(unittest.TestCase):
    def test_subsystems_and_partitions(self):
        d, half = roots()
        orbit = subsystems()
        self.assertEqual(Counter(len(r & d) for r in orbit), {24: 35, 56: 1})
        self.assertEqual(orbit, {d} | {frozenset(reflect(x, b) for x in d)
                                       for b in half})
        for b in half:
            common = frozenset(reflect(x, b) for x in d) & d
            self.assertEqual(common, {x for x in d if dot(x, b) == 0})
        self.assertEqual({sum(dot(x, y) == 0 for y in d | half)
                          for x in d | half}, {60})

    def test_hurwitz(self):
        self.assertEqual(len(signatures()), 9)
        self.assertEqual(check_hurwitz(1),
                         {"S8": 6431, "A8": 598, "genera": 79, "inertia": 34})
        self.assertEqual(check_hurwitz(0),
                         {"S8": 2634, "A8": 328, "genera": 19, "inertia": 10})

    def test_two_fixed_point_counts(self):
        transposition = (1, 1, 1, 1, 1, 1, 2)
        double = (1, 1, 1, 1, 2, 2)
        triple = (1, 1, 1, 1, 1, 3)
        self.assertEqual(fixed([2]*16, [transposition]*16, False), 11520)
        self.assertEqual(fixed([2]*2+[3]*6, [double]*2+[triple]*6, True), 96)

    def test_two_branches_of_node(self):
        degrees = []
        for a in range(1, 8):
            for b in range(1, 9-a):
                values = [Fraction(1, a)]*a + [Fraction(-1, b)]*b + [0]*(8-a-b)
                exact = sum(max(0, sum(s)) for s in combinations(values, 4))/70
                self.assertEqual(node_degree(a, b), exact)
                degrees.append(exact)
        self.assertEqual(min(degrees)*20160/4, 648)
        with self.assertRaises(ValueError):
            node_degree(5, 4)


if __name__ == "__main__":
    unittest.main()
