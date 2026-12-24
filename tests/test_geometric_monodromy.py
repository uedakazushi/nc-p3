import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from verify_geometric_monodromy import (  # noqa: E402
    cocycle, cover_counts, enumerate_covers, nerve, transport,
)


class TestGeometricMonodromy(unittest.TestCase):
    def test_faces(self):
        self.assertEqual(
            [sum(len(face) == i for face in nerve()) for i in range(1, 7)],
            [17, 30, 36, 24, 8, 1],
        )
        self.assertEqual(cocycle(), (17, 30, 36, 10, 19))

    def test_directed_cycles(self):
        for s, expected in [("QBCQ", 1), ("QCBQ", -1), ("BCWB", 0)]:
            self.assertEqual(sum(map(transport, s, s[1:])), expected)

    def test_monodromy_pairs(self):
        for d in range(1, 6):
            self.assertEqual(enumerate_covers(d), cover_counts(d))

    def test_independent_translations(self):
        self.assertEqual(cover_counts(12), (1, 7, 28))
        with self.assertRaises(ValueError):
            cover_counts(0)


if __name__ == "__main__":
    unittest.main()
