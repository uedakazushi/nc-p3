import unittest

from computations import octad_del_pezzo as dp


class OctadDelPezzoTests(unittest.TestCase):
    def test_root_isometry(self):
        self.assertEqual(dp.lattice(), (63, 2))

    def test_saturated(self):
        self.assertEqual(dp.defects(4, (4, 4)), {1, 3})
        self.assertEqual(dp.defects(8, (8,)), {1, 3, 5, 7})
        self.assertEqual(dp.defects(2, (2, 2, 2, 2)), {1})

    def test_unsaturated(self):
        self.assertFalse(dp.defects(3, (4, 3, 1)))
        self.assertEqual(dp.defects(4, (4, 3, 1)), set(range(4)))
        for m in range(9, 13):
            self.assertEqual(dp.lift_check(m), (22, []))

    def test_mark_cover(self):
        self.assertEqual([dp.transvections(m) for m in range(2, 9)],
                         [3, 4, 6, 12, 12, 24, 24])

    def test_composite_levels(self):
        for m in (15, 18, 20, 24, 30, 35):
            self.assertEqual(dp.transvections(m), dp.mark_count(m))


if __name__ == "__main__":
    unittest.main()
