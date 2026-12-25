from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from plane_node_affine import allowed, canonical, cases, line, permute, solutions


class PlaneNodeAffine(unittest.TestCase):
    def test_single(self):
        triple = cases()[0]
        self.assertTrue(allowed(*triple))
        self.assertEqual(solutions(*triple), {canonical(triple)})

    def test_double(self):
        a, b, c = cases()[1]
        alt = permute(a, (1, 2, 0, 3))
        self.assertEqual(line(a, alt), (-146, 109, 58, -21))
        self.assertTrue(allowed(alt, b, c))
        expected = {((0, 1, -18, -4), (0, 2, -145, -29), (0, 23, -87, -29)),
                    ((0, 1, -18, -4), (0, 29, -116, 31), (0, 29, -58, 52))}
        self.assertEqual(solutions(a, b, c), expected)
        self.assertEqual({canonical((r, b, c)) for r in (a, alt)}, expected)

    def test_extra_collinearity(self):
        a, b, _ = cases()[0]
        self.assertFalse(allowed(a, b, (0, 1, 3, 3)))
        self.assertFalse(allowed(a, b, a))


if __name__ == "__main__":
    unittest.main()
