from itertools import permutations, product
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_two_triples import checks, reconstruct, sample_triples
from septic_two_torelli import add, neg, twice


class SepticTriples(unittest.TestCase):
    def test_cross_ratios(self):
        counts = checks()
        self.assertEqual(len(counts), 7)
        self.assertEqual(set(counts.values()), {96})

    def test_choices(self):
        for _, _, triple in sample_triples():
            branch, bundle = reconstruct(triple)
            choices = set()
            for origin in branch:
                for f in (lambda z: z, neg):
                    r = frozenset(f(add(z, neg(origin))) for z in branch)
                    choices.add((r, f(add(bundle, neg(twice(origin))))))
            for order in permutations(triple):
                for flip in product((False, True), repeat=3):
                    r, l = reconstruct([neg(t) if b else t for t, b in zip(order, flip)])
                    self.assertIn((frozenset(r), l), choices)

    def test_collision(self):
        with self.assertRaises(ValueError):
            reconstruct([None, (1, 45), (1, 56)])


if __name__ == "__main__":
    unittest.main()
