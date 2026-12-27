"""Exact finite checks for the Igusa section and residue statements."""
from collections import Counter
from itertools import combinations
import unittest

from computations.verify_walsh_igusa import (
    CLASSES, KAPPA, VECTORS, kernel_spaces, line_support, nonsingular,
    pattern_counts, planes, six_marks, zero_plane,
)


class IgusaForms(unittest.TestCase):
    def test_incidence(self):
        marks = six_marks()
        self.assertEqual(len(marks), 6)
        self.assertEqual(sum(nonsingular(f) and nonsingular(f ^ KAPPA)
                             for f in range(64)), 12)
        isotropic = planes()
        self.assertEqual(len(isotropic), 15)
        stars = {}
        for a in marks:
            stars[a] = {p for p in isotropic if zero_plane(a, p)}
            self.assertEqual(len(stars[a]), 5)
            self.assertEqual(Counter(x for p in stars[a] for x in p),
                             Counter(VECTORS))
        self.assertEqual({frozenset(a for a in marks if p in stars[a])
                          for p in isotropic},
                         {frozenset(ab) for ab in combinations(marks, 2)})
        self.assertEqual(len({a ^ b for a, b in combinations(marks, 2)}), 15)

    def test_ramification(self):
        distribution = Counter()
        for f in CLASSES:
            support = line_support(f)
            self.assertEqual(support, line_support(f ^ KAPPA))
            distribution[len(support)] += 1
            self.assertEqual(len(support) == 15, f in six_marks())
            for x in VECTORS:
                count = sum(not zero_plane(f, p) for p in planes() if x in p)
                self.assertEqual(count, 2 if x in support else 0)
        self.assertEqual(distribution, {0: 1, 9: 10, 12: 15, 15: 6})

    def test_all_subspaces(self):
        self.assertEqual(Counter(len(space) for space in kernel_spaces()),
                         {1: 1, 2: 31, 4: 155, 8: 155})
        counts = pattern_counts()
        self.assertEqual(sum(sum(row.values()) for row in counts.values()), 342)
        self.assertEqual({k: set(row) for k, row in counts.items()}, {
            ((1, 1, 1, 1, 1, 1), True): {0},
            ((1, 1, 1, 1, 1, 1), False): {0, 1},
            ((2, 1, 1, 1, 1), True): {0},
            ((2, 1, 1, 1, 1), False): {0, 1, 2},
            ((3, 1, 1, 1), True): {0},
            ((3, 1, 1, 1), False): {1, 3},
            ((2, 2, 2), True): {0},
            ((2, 2, 2), False): {0, 2},
            ((4, 2), True): {0},
        })


if __name__ == "__main__":
    unittest.main()
