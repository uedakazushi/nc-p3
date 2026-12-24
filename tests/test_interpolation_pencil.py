"""Half-anticanonical pencils and secant degrees."""

from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from interpolation_pencil import (corank, evaluate, marks, pencil, point,
                                  secant_degree)


class InterpolationTests(unittest.TestCase):
    def test_eight(self):
        self.assertEqual(pencil(4), (70, 2, (3, 3, 3, 3, 4), (2,)*5))

    def test_twelve(self):
        self.assertEqual(pencil(6), (924, 2, (3, 3, 3, 3, 4), (4,)*5))

    def test_one_value_changed(self):
        d = 6
        p = marks(d)
        E = evaluate(d, point(d+1))
        vals = [x for x, _ in p]
        for j in range(4):
            vals[2*j] += 1
            self.assertEqual(corank(E, vals), d-3-j)

    def test_proper_secants(self):
        for k in range(1, 21):
            self.assertEqual(secant_degree(2*k+1, k), 2*k+1)
            self.assertEqual(secant_degree(2*k+2, k), (k+1)**2)

    def test_improper(self):
        with self.assertRaises(ValueError):
            secant_degree(6, 3)


if __name__ == '__main__':
    unittest.main()
