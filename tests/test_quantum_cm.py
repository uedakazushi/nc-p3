import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))

from quantum_cm import diag, examples, lattices, quotient_lines


class SquarePeriods(unittest.TestCase):
    def test_forms(self):
        for a, b, c in [(1, 1, 1), (1, 0, 1), (2, 1, 2), (2, 2, 3), (2, 0, 3)]:
            t, y = lattices(a, b, c)
            self.assertEqual(t.det(), 4*a*c-b*b)
            self.assertEqual(y.det(), (16 if b % 2 else 4)*t.det())
            self.assertEqual(all(i % 4 == 0 for i in y.diagonal()), bool(b % 2))

    def test_lines(self):
        self.assertEqual(len(quotient_lines(1, 1, 1)), 3)
        self.assertEqual(quotient_lines(2, 1, 2), [(1, 1)])

    def test_fibers(self):
        self.assertEqual(examples(5), (diag(1, 1), diag(2, 1)))
        self.assertEqual(examples(6), (diag(1, 1), diag(1, 2)))


if __name__ == "__main__":
    unittest.main()
