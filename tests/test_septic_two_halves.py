from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_two_halves import affine, orbit, quotient, ratio


class SepticHalves(unittest.TestCase):
    def test_fibers(self):
        p = 43
        points = [(1, 0)] + [(x, 1) for x in range(p)]
        for lam in range(2, p):
            marks = orbit(lam, (1, 0))
            fibers = {}
            for v in points:
                q = quotient(marks, v, p)
                fibers.setdefault(q, set()).add(affine(v, p))
            for v in points:
                self.assertEqual(fibers[quotient(marks, v, p)],
                                 {affine(w, p) for w in orbit(lam, v)})

    def test_coordinates(self):
        p = 101
        marks = [(2, 3), (2, 1), (-2, 1), (0, 1)]
        transform = lambda x, y: (3*x+2*y, x-y)
        moved = [transform(*pt) for pt in marks]
        self.assertEqual(ratio(marks, p), ratio(moved, p))
        for v in marks+[(1, 0), (23, 1)]:
            self.assertEqual(quotient(marks, v, p), quotient(moved, transform(*v), p))

    def test_degenerate_marks(self):
        with self.assertRaises(ValueError):
            quotient([(1, 0)]*4, (2, 5), 29)


if __name__ == "__main__":
    unittest.main()
