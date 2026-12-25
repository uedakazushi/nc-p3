import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))

from harmonic_surface import Rational, conic, lattice, middle, tangent


class MarkedSections(unittest.TestCase):
    def test_surface(self):
        self.assertEqual(conic(), 0)
        self.assertEqual(middle(), Rational(1, 4))

    def test_half(self):
        self.assertEqual(tangent(), 0)

    def test_height(self):
        self.assertEqual(lattice(), (64, 1, 16))


if __name__ == "__main__":
    unittest.main()
