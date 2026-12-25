import itertools
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from reflection_quartet import (  # noqa: E402
    TRANSVERSALS, TRIPLES, compatible_actions, defects, move, octet_symmetries,
    paired_group, representative, signed_types,
)


def explicit_indices(g, triples):
    points = [tuple(sorted(x*y for x, y in zip(t, signs, strict=True)))
              for t in triples for signs in itertools.product((1, -1), repeat=3)]

    def parity(t):
        return tuple(sorted(abs(i) for i in t)), sum(i < 0 for i in t) % 2

    def index(d):
        n = len(d)
        while d:
            n -= 1
            t = next(iter(d))
            while t in d:
                t = d.pop(t)
        return n

    b = {t: tuple(sorted(move(g, i) for i in t)) for t in points}
    a = {parity(t): parity(t1) for t, t1 in b.items()}
    x, y = index(a), index(b)
    return x, y-4*x


class TestReflectionQuartet(unittest.TestCase):
    def test_cycle_types(self):
        for kind in signed_types():
            g = representative(kind)
            self.assertEqual(defects(g, TRIPLES)[1:], explicit_indices(g, TRIPLES))

    def test_transversals(self):
        for g in paired_group():
            self.assertEqual(defects(g, TRANSVERSALS)[1:],
                             explicit_indices(g, TRANSVERSALS))

    def test_genus_bounds(self):
        (n, full), (m, paired) = compatible_actions()
        self.assertEqual((n, m), (34, 1536))
        self.assertTrue(all(a % 4 == 0 for _, a, _ in full))
        self.assertEqual(paired[1:], [(2, 4, 8), (2, 8, 0), (3, 8, 8), (4, 10, 8),
                                      (4, 12, 0), (6, 12, 4), (8, 12, 8)])
        candidates = []
        for r in range(3, 8):
            for indices in itertools.combinations_with_replacement(paired[1:], r):
                if (sum(x[1] for x in indices) == 30 and
                        sum(x[2] for x in indices) in {6, 8}):
                    candidates.append(tuple(i[0] for i in indices))
        self.assertEqual(candidates, [(2, 4, 4)])

    def test_branch_symmetries(self):
        self.assertEqual(octet_symmetries(),
                         [tuple(range(8)), (1, 0, 3, 2, 5, 4, 7, 6)])
        with self.assertRaises(ValueError):
            octet_symmetries(101, 2)

    def test_base_change(self):
        involutions = [(2, 1, 4, 3), (2, 1, 3, 4), (1, 3, 2, 4)]

        def mul(a, b):
            return tuple(a[i-1] for i in b)

        identity = (1, 2, 3, 4)
        self.assertTrue(all(mul(g, g) == identity for g in involutions))
        # Track the quadratic cover, branched at the two double transpositions.
        generated = {(identity, 0)}
        for _ in range(48):
            new = {(mul(a, b), e ^ (j == 0))
                   for a, e in generated for j, b in enumerate(involutions)}
            if new <= generated:
                break
            generated |= new
        self.assertEqual(len(generated), 48)


if __name__ == "__main__":
    unittest.main()
