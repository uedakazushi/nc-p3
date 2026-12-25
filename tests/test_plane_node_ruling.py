from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from plane_node_ruling import D, H, ODD_SURFACE, SIX, component, product, section


class PlaneNodeRuling(unittest.TestCase):
    def test_components(self):
        self.assertEqual((product(D, D), product(H, H), product(H, D)), (-2, 2, 0))
        for i in SIX:
            a, b = component(i, 0), component(i, 1)
            self.assertEqual(product(a, b), 1)
            for c in a, b:
                self.assertEqual((product(c, c), product(c, D), product(c, H)), (-1, 1, 1))

    def test_sections(self):
        self.assertEqual(len(ODD_SURFACE), 32)
        for a in ODD_SURFACE:
            s = section(a)
            self.assertEqual((product(s, s), product(s, D), product(s, H)), (-1, 0, 1))
            for i in SIX:
                for j in (0, 1):
                    self.assertEqual(product(s, component(i, j)), ((a >> i) & 1) ^ j)
            for b in ODD_SURFACE:
                self.assertEqual(product(s, section(b)), (a ^ b).bit_count()//2-1)


if __name__ == "__main__":
    unittest.main()
