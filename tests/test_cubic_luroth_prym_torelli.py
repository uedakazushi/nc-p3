import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
import cubic_luroth_prym_torelli as t


class PrymRanks(unittest.TestCase):
    def test_transitive_orbit(self):
        v, a = t.graph()
        self.assertEqual(len(v), 8400)
        for i in range(7):
            self.assertEqual(len({b[i] for b in a}), 8400)
        self.assertEqual(sum(s[0] == s[1] for s in v), 660)

    def test_topological_rank(self):
        v, _ = t.graph()
        for s in v:
            a, b = s[:2]
            e = 5 if a == b else 3
            self.assertEqual(e-t.components(s, 0), t.rank(a, b))

    def test_words(self):
        self.assertEqual(t.distinguish(), [30, 237, 1582, 5387, 8092, 8386, 8400])


if __name__ == '__main__':
    unittest.main()
