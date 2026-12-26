"""Exact tests for the transport and algebra identities of isolated split."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
import verify_isolated_split_division as iso


class IsolatedDivisionTests(unittest.TestCase):
    def test_transports(self):
        iso.check_edge()

    def test_identities(self):
        iso.check_forms()

    def test_mixed_triples(self):
        for i in (0, 1):
            self.assertEqual(iso.one_across(i, 2, 3), ((2, i, iso.r**3 * iso.w**2),))
            self.assertEqual(iso.cross(1, 3, i, 1), ((i, 1, iso.r**3 * iso.w**2),))

    def test_all_cubic_overlaps(self):
        a, b = [iso.Form(0, 1, {(0, k): 1}) for k in (1, 0)]
        c, d = [iso.Form(1, 0, {(j, 0): 1}) for j in (1, 0)]
        for e in (a, b, c, d):
            for f in (a, b, c, d):
                for g in (a, b, c, d):
                    self.assertEqual((e*f)*g, e*(f*g))


if __name__ == "__main__":
    unittest.main()
