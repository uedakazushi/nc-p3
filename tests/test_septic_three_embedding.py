from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_three_embedding import certificate, infinity, p


class SepticThreeEmbedding(unittest.TestCase):
    def test_infinity(self):
        self.assertEqual(infinity(0), [25, 20, 0, 0])
        self.assertEqual(infinity(1), [14, -27, 0, 0])
        self.assertNotEqual((25*(-27)-20*14) % p, 0)

    def test_secants_and_tangents(self):
        self.assertEqual(certificate(0), (84, 98, 1))

    def test_two_marks(self):
        self.assertEqual(certificate(1), (112, 126, 1))


if __name__ == "__main__":
    unittest.main()
