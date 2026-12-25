from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_two_grid import action, apply_swap, candidates, count


class SepticGrid(unittest.TestCase):
    def test_overlap(self):
        a = {0, 1, 3}
        sets = [{7, 12, 20}, {0, 12, 20}, {0, 1, 20}, a]
        self.assertEqual([count(a, b) for b in sets], [(9, 0), (5, 0), (2, 1), (0, 3)])

    def test_swaps(self):
        a, b = {0, 1, 3}, {7, 12, 20}
        for r, s, c in candidates(a, b):
            x, y = a-{r}
            h, k = b-{s}
            self.assertNotIn(c, b)
            self.assertEqual([apply_swap(x, y, h, k, z) for z in (x, y, h, k, c)],
                             [y, x, k, h, s])
        self.assertEqual(apply_swap(1, -1, 2, -2, 0), 0)

    def test_action(self):
        group = action()
        self.assertEqual(len(group), 36)
        self.assertEqual(len({t[0] for t in group}), 9)


if __name__ == "__main__":
    unittest.main()
