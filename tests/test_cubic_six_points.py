"""Finite checks for the E6 lattice and the six marked points."""

from collections import Counter
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))

import cubic_six_points as six


class SixPointTests(unittest.TestCase):
    def test_form(self):
        gram = six.gram_check()
        self.assertEqual(gram.det(), 3)
        self.assertEqual(gram.trace(), 12)

    def test_mirrors(self):
        lines = sorted(six.weyl_orbit(six.E[0]))
        for p in six.reflection_permutations(lines, six.weyl_orbit(six.ROOTS[0])):
            self.assertEqual(sum(x != y for x, y in enumerate(p)), 12)
            self.assertTrue(all(p[p[i]] == i for i in range(27)))

    def test_flex_marking(self):
        flex = six.flex_check()
        self.assertEqual(six.group_order(), 3*flex)

    def test_restriction(self):
        for x in six.flex_seed():
            for r in six.ROOTS:
                y = six.marking_step(x, r)
                self.assertEqual(six.value(y, six.H), six.ZERO)
                self.assertEqual(six.marking_step(y, r), x)
                for a in (six.D, *six.E):
                    self.assertEqual(six.value(x, six.reflect(a, r)), six.value(y, a))

    def test_incidence(self):
        lines = six.weyl_orbit(six.E[0])
        for a in lines:
            self.assertEqual(Counter(six.dot(a, b) for b in lines),
                             {-1: 1, 0: 16, 1: 10})


if __name__ == "__main__":
    unittest.main()
