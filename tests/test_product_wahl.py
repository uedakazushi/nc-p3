import sys
import unittest
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from product_wahl import (  # noqa: E402
    MINORS, POLAR, contractions, rank_test, symmetric_forms,
)


class TestProductWahl(unittest.TestCase):
    def test_syzygies(self):
        matrix = sp.Matrix(4, 4, sp.symbols("x:16"))
        minors = [matrix.extract(a, b).det() for a, b in MINORS]
        self.assertEqual(len(list(contractions())), 96)
        for rel in contractions():
            self.assertEqual(sp.expand(sum(s*matrix[k]*minors[m] for m, k, s in rel)), 0)

    def test_weyl(self):
        self.assertEqual(rank_test([POLAR, *symmetric_forms()]), (36, 0, 16, 16))

    def test_basis_and_factors(self):
        a, b, c, d = symmetric_forms()
        self.assertEqual(rank_test([b+a, c, d, a, POLAR.T-3*c], 1013), (36, 0, 16, 16))

    def test_bad_sections(self):
        forms = [POLAR, *symmetric_forms()]
        for p in (2, 55):
            with self.assertRaises(ValueError):
                rank_test(forms, p)
        for bad in (forms[1:], forms[1:]+[forms[-1]], forms[1:]+[sp.eye(3)]):
            with self.assertRaises(ValueError):
                rank_test(bad)

    def test_dependent_quadrics(self):
        # The coordinate section has an entire row of zeros.
        with self.assertRaisesRegex(ValueError, "dependent quadrics"):
            rank_test([sp.eye(16).row(i).reshape(4, 4) for i in range(5)])


if __name__ == "__main__":
    unittest.main()
