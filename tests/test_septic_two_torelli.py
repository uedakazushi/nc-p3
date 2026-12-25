from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_two_torelli import A, ELL, M, P, T, add, checks, evaluations, seven, twice


class SepticTorelli(unittest.TestCase):
    def test_marked(self):
        self.assertEqual(checks(), [(None, T)])
        self.assertEqual(twice(add(add(A[0], A[1]), A[2])), (1, 45))
        self.assertEqual(twice(add(ELL, M)), (64, 33))

    def test_derivative(self):
        m = evaluations()
        self.assertEqual(list(m[:, 0]), [0, 0, 0])
        self.assertEqual(m[:, 1:].det() % P, 86)

    def test_separation(self):
        values = seven()
        self.assertEqual(values, [11, 57, 91, 93, 66, 51, 10])
        self.assertEqual(len(set(values)), 7)


if __name__ == "__main__":
    unittest.main()
