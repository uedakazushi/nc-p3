from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_two_torelli import (A, ELL, M, P, T, TORSION, add, checks, evaluations,
                                 on_curve, neg, projection, seven, twice)
from septic_two_halves import affine


class SepticTorelli(unittest.TestCase):
    def test_marked(self):
        self.assertEqual(checks(), [(None, T)])
        self.assertEqual(twice(add(add(A[0], A[1]), A[2])), (1, 45))
        self.assertEqual(twice(add(ELL, M)), (64, 68))

    def test_degree_two_fibers(self):
        points = [None] + [(x, y) for x in range(P) for y in range(P) if on_curve((x, y))]
        for e in [M] + [add(ELL, t) for t in TORSION]:
            fibers = {}
            for c in points:
                value = affine(projection(c, e), P)
                fibers.setdefault(value, set()).add(c)
            self.assertEqual(fibers[None], {None, e})
            self.assertEqual(fibers[0], {T, add(T, e)})
            for f in fibers.values():
                c = next(iter(f))
                self.assertEqual(f, {c, add(e, neg(c))})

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
