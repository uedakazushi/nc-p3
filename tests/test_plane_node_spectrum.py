from pathlib import Path
import sys
import unittest
from flint import nmod_poly

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from plane_node_spectrum import separate, traces, jacobian, fiber, P


class PlaneNodeSpectrum(unittest.TestCase):
    def test_six(self):
        first, polynomial, rational = separate()
        self.assertEqual(first, 564)
        self.assertEqual(polynomial, [710, 940, 427, 729, 396, 629, 1])
        self.assertEqual(rational, [7, 63])
        f = nmod_poly(polynomial, P)
        self.assertEqual(sorted((g.degree(), e) for g, e in f.factor()[1]),
                         [(1, 1), (1, 1), (4, 1)])

    def test_reciprocals(self):
        ring, points = fiber()
        for u in points:
            self.assertFalse(jacobian(u).is_zero())
            self.assertEqual(traces(ring, u), traces(ring, [1/x for x in u]))


if __name__ == "__main__":
    unittest.main()
