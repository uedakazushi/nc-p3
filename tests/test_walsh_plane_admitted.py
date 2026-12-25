"""Fibres of the forgetful map on one exceptional bitangent."""

from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
import walsh_plane_admitted as adm


class AdmittedTests(unittest.TestCase):
    def test_rank_nine(self):
        for t in range(1, 12):
            self.assertEqual(sum(adm.distribution(t).values()), 8192)
            self.assertIn(adm.trivial_block(t), adm.distribution(t))

    def test_odd_forms(self):
        for e in adm.strata()[1]:
            self.assertEqual(sum(adm.form(e, u) for u in adm.space()), 36)

    def test_all_fibres(self):
        self.assertEqual(adm.row(1), (1856, 4032, 2304, 0, 552960))
        self.assertEqual(adm.row(2), (28, 0, 8164, 0, 1044992))
        self.assertEqual(adm.row(3), (1, 0, 8191, 0, 1048448))

    def test_trivial_block(self):
        self.assertEqual(adm.row(4), (0, 1, 8191, 72, 1048520))
        for t in (5, 7):
            self.assertEqual(adm.row(t), (0, 1, 8191, 126, 1048574))
        for t in (6, 8, 100):
            self.assertEqual(adm.row(t), (0, 0, 8192, 128, 1048576))
