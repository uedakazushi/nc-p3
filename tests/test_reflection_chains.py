from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from reflection_chains import (  # noqa: E402
    configurations, cover, moduli, nearby, norm, partitions, primitive_seeds, scale,
)


class TestReflectionChains(unittest.TestCase):
    def test_saturations(self):
        self.assertEqual(len(partitions(10)), 42)
        self.assertEqual({parts for parts, k, _ in configurations() if k == 1},
                         set(partitions(10)))
        records = [r for r in configurations() if r[1] != 1]
        self.assertEqual(records, [
            ((3, 3, 3, 1), 3, (2, 2, 2, 0)),
            ((5, 5), 5, (2, 4)),
            ((6, 3, 1), 3, (4, 2, 0)),
            ((9, 1), 3, (6, 0)),
        ])
        for parts, k, x in records:
            m = moduli(parts)
            for j in range(1, k):
                self.assertEqual(norm(scale((0, *x), j, m), m), 4)

    def test_gluing(self):
        self.assertEqual(primitive_seeds(), [20, 4, 4])

    def test_covers(self):
        self.assertEqual(cover((9, 1), 3, (6, 0)), ([1, 1, 1, 5], 24, 12))
        self.assertEqual(cover((6, 3, 1), 3, (4, 2, 0)), ([1, 1, 1, 1, 3], 24, 12))
        self.assertEqual(cover((3, 3, 3, 1), 3, (2, 2, 2, 0)), ([1]*6, 24, 12))
        self.assertEqual(cover((5, 5), 5, (2, 4)), ([1, 1], 24, 20))

    def test_splittings(self):
        adj = {(a, k): nearby(a, k, x) for a, k, x in configurations()}
        self.assertEqual(sum(len(v)-1 for v in adj.values()), 661)
        for a, reach in adj.items():
            self.assertIn(a, reach)
            self.assertIn(((1,)*10, 1), reach)
            self.assertTrue(all(adj[b] <= reach for b in reach))
        self.assertEqual({b for b in adj[(9, 1), 3] if b[1] > 1},
                         {((9, 1), 3), ((6, 3, 1), 3), ((3, 3, 3, 1), 3)})
        self.assertNotIn(((6, 3, 1), 1), adj[(9, 1), 3])
        self.assertEqual({b for b in adj[(5, 5), 5] if b[1] > 1}, {((5, 5), 5)})


if __name__ == "__main__":
    unittest.main()
