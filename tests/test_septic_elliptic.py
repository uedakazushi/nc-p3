"""Double covers from smooth elliptic curves and the five semistable types."""

from dataclasses import replace
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_elliptic import (EllipticData, Outside, check_norm, from_chart,
                             resultant, x, y)
from septic_category import key
from septic_inverse import ordered_edge


class SepticEllipticTests(unittest.TestCase):
    def test_split_norm(self):
        check_norm()
        self.assertEqual(resultant(x**2, y**2), 1)
        self.assertEqual(resultant(y**2, x*y+y**2), 0)
        with self.assertRaises(Outside):
            from_chart((0, 1, 0, 1, 0, 0, 0, 0))

    def test_all_six_double_covers(self):
        for seed, nodes, degrees in [
            ("0101110", 0, (4,)), ("0101010", 1, (4,)), ("0001101", 2, (2, 2)),
            ("0101001", 2, (3, 1)), ("0001001", 3, (2, 1, 1)),
            ("0000001", 4, (1, 1, 1, 1)),
        ]:
            with self.subTest(seed=seed):
                z = tuple(map(int, seed+"1"))
                data = from_chart(z)
                self.assertEqual(data.profile()[1:], (nodes, degrees))
                self.assertEqual(data.category_key(), key(ordered_edge(z)))

    def test_change_of_eigenframes_lifts_and_pencil(self):
        original = from_chart((1, 1, 2, 3, 5, 7, 11, 13))
        g = sp.diag(sp.Matrix([[2, 1], [1, 2]]), sp.Matrix([[2, 3], [1, 1]]))
        a, b, c = [g.T*m*g for m in (original.first, original.second, original.branch)]
        # Interchange the two points and multiply the section by a nonsquare.
        transformed = EllipticData(2*a+b, a-b, g.inv()*sp.Matrix([0, 1, 0, -1]),
                                   3*c+a-2*b)
        self.assertEqual(transformed.profile(), original.profile())
        self.assertEqual(transformed.category_key(), original.category_key())

    def test_excluded_sections(self):
        data = from_chart((1, 1, 2, 3, 5, 7, 11, 13))
        with self.assertRaisesRegex(Outside, "simple"):
            replace(data, branch=sp.diag(2, 0, 1, 0)).canonical()
        delta = sp.zeros(4)
        delta[0, 3] = delta[3, 0] = 1
        with self.assertRaisesRegex(Outside, "Anti-invariant"):
            replace(data, branch=data.branch+delta).canonical()

    def test_bell_opposite_edge(self):
        z = (0, 0, 0, 0, 0, 0, 1, 0)
        a, b = from_chart(z), from_chart(z[:-1]+(1,))
        self.assertEqual(a.profile(), b.profile())
        self.assertTrue(a.branch.extract([0, 2], [0, 2]).is_zero_matrix)
        self.assertFalse(b.branch.extract([0, 2], [0, 2]).is_zero_matrix)
        self.assertEqual(a.category_key(), key(ordered_edge(z)))
        self.assertNotEqual(a.category_key(), b.category_key())


if __name__ == "__main__":
    unittest.main()
