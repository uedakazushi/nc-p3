"""The transitive tuples with rank sum eight and positive normalized genus."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from verify_contact_transitive import census, invariants
from cubic_contact_monodromy import GENERATORS


class TestContactTransitive(unittest.TestCase):
    def test_rank(self):
        for g in GENERATORS:
            self.assertEqual(invariants(g), (1, 6))

    def test_tuples(self):
        counts, profiles = census()
        expected = {
            ((2, 2, 2, 2), 648): [0, 0, 0, 0, 0, 0, 9],
            ((2, 2, 2, 2), 25920): [0, 0, 189, 792, 864, 304, 30],
            ((2, 2, 4), 648): [1, 0, 0, 2, 0, 0, 0],
            ((2, 2, 4), 25920): [0, 22, 67, 40, 5, 0, 0],
            ((2, 3, 3), 51840): [0, 38, 42, 93, 61, 0, 0],
            ((3, 5), 51840): [0, 3, 0, 0, 0, 0, 0],
            ((4, 4), 25920): [0, 4, 1, 0, 0, 0, 0],
        }
        self.assertEqual(dict(counts), {
            (p, order, i): n for (p, order), row in expected.items()
            for i, n in enumerate(row, 1) if n})
        self.assertEqual(profiles, {
            648: ((1, False), (1, False), (1, True), (8, False), (8, False), (8, True))})
