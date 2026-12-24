"""The persistence arrangements in dimensions three to six."""

import sys
import unittest
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from reflection_reye_walls import examples, flats, gram, incidence, segre


class ReyeWallTests(unittest.TestCase):
    def test_counts(self):
        values = {'D4a': [1, 4, 6, 1], 'D4b': [1, 4, 6, 1],
                  'D5': [1, 6, 15, 11, 1], 'E6': [1, 10, 45, 75, 30, 1]}
        for name, ts in examples().items():
            actual = flats(ts)
            self.assertEqual(Counter(actual.values()), dict(enumerate(values[name])))
            if name == 'E6':
                self.assertEqual(Counter(len(s) for s, r in actual.items() if r == 3),
                                 {3: 60, 4: 15})

    def test_segre(self):
        g = gram(segre())
        self.assertEqual(g*g, 6*g)
        self.assertEqual(g.rank(), 5)

    def test_triangles(self):
        ts = incidence('012 034 156 357 468 278')
        self.assertEqual(gram(ts).det(), 2**5*8)
        self.assertEqual(len(flats(ts)), 64)


if __name__ == '__main__':
    unittest.main()
