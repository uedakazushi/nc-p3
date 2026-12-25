from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from reflection_pair_cover import centralizer, profiles


class PairCover(unittest.TestCase):
    def test_inertia(self):
        result = profiles()
        self.assertEqual(sum(result.values()), 764)
        for (k, overlap), (e, count, genus) in result:
            self.assertEqual(e, 1 if overlap == 2 else
                             2 if k == 4 or overlap == 1 else 4)
            self.assertEqual(count * e, 4)
            self.assertEqual(genus, 1+e*(4-k))

    def test_elliptic(self):
        types = {result for _, result in profiles() if result[-1] == 1}
        self.assertEqual(types, {(2, 2, 1), (1, 4, 1)})

    def test_klein(self):
        for p in (3, 5, 7, 11, 13):
            self.assertEqual(centralizer(p),
                             {(0, 1, 1, 0), (0, 1, p-1, 0),
                              (1, 0, 0, 1), (1, 0, 0, p-1)})


if __name__ == "__main__":
    unittest.main()
