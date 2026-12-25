import sys
from itertools import permutations
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
import cubic_luroth_resolvent as r


class Resolvent(unittest.TestCase):
    def test_disjoint_triples(self):
        a = r.cases(3)
        self.assertEqual(len(a), 78)
        self.assertEqual([key for key, rank in a.items() if rank < 8], [r.GENUINE])
        self.assertEqual(a[r.GENUINE], 7)

    def test_permutations(self):
        for b in (r.GENUINE, next(iter(r.cases(3)))):
            self.assertEqual({r.test_blocks(t) for t in permutations(r.parts(b))}, {r.cases(3)[b]})

    def test_disjoint_quintuples(self):
        a = r.cases(5)
        self.assertEqual(len(a), 880)
        self.assertEqual(set(a.values()), {3})
        self.assertEqual([sum(len(key) == n for key in a) for n in range(5, 9)], [14, 143, 345, 378])


if __name__ == '__main__':
    unittest.main()
