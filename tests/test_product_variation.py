import sys
import unittest
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from product_variation import (  # noqa: E402
    CUTS, P, orthogonal, reduce_scalar, samples, skew, triple, variation,
)


class TestProductVariation(unittest.TestCase):
    def test_all_ranks(self):
        groups = {30: ["N", "P", "W/B/negative", "op33", "op76"],
                  29: ["Q", "E", "extra", "isolated", "I45", "I63"],
                  28: ["mixed"], 27: ["L", "S"]}
        table = {k: (24, r, r) for r, names in groups.items() for k in names}
        table["septic"] = (24, 29, 30)
        self.assertEqual({k: variation(rel) for k, rel in samples()}, table)

    def test_commutative(self):
        self.assertEqual(variation([skew(i, j) for i in range(4) for j in range(i)]),
                         (15, 15, 15))

    def test_pairing_and_conjugate(self):
        rel = triple(76)
        dual = orthogonal(rel)
        self.assertEqual(len(dual), 10)
        self.assertTrue(all(reduce_scalar((q.T*j).trace()) == 0 for q in rel for j in dual))
        self.assertEqual(variation(rel), (24, 30, 30))

    def test_mixed_and_septic(self):
        cases = dict(samples())
        self.assertEqual(variation(cases["mixed"], CUTS[::-1]), (24, 28, 28))
        self.assertEqual(variation([m.T for m in cases["septic"]]), (24, 29, 30))

    def test_constants(self):
        self.assertTrue(all((i*i+1) % P == 0 for i in (33, 76)))
        self.assertTrue(all((w*w+w+1) % P == 0 for w in (45, 63)))
        t = sp.symbols("t")
        self.assertEqual(sp.resultant(t**4-10*t**2-9*t+88, 2*t*t-3*t+2, t), 103842)

    def test_bad_bases(self):
        rel = next(samples())[1]
        with self.assertRaises(ValueError):
            variation(rel, [CUTS[0]]*5)
        with self.assertRaises(ValueError):
            variation([rel[0]]*6)


if __name__ == "__main__":
    unittest.main()
