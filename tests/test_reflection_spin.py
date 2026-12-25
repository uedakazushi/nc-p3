"""Checks for the W(D4) reconstruction and the two quadratic pullbacks."""

import sys
import unittest
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from reflection_pencil_groups import cycle_type, multiply
from reflection_spin import (
    CASES, EVEN, ROWS, TYPES, example, permutation, restrict, special_values,
)
from reflection_triality import IDENTITY, SIGNED, line_action, order


def orbit_index(p):
    """Independently recover the index by averaging fixed point counts."""
    x, fixed = bytes(range(len(p))), 0
    for _ in range(order(p)):
        fixed += sum(i == j for i, j in enumerate(x))
        x = multiply(x, p)
    return len(p)-fixed//order(p)


class SpinTest(unittest.TestCase):

    def test_profiles(self):
        self.assertEqual(len(EVEN), 192)
        self.assertEqual(Counter(TYPES.values()), {
            'P': 12, 'Lv': 6, 'Lj': 6, 'Lk': 6, 'I': 1, 'U': 12, 'Q': 32,
            'Fv': 24, 'Fj': 24, 'Fk': 24, 'V': 12, 'W': 32})
        for p, r in TYPES.items():
            for i, q in enumerate((p, line_action(p)), 1):
                self.assertEqual(ROWS[r][i], ''.join(
                    str(orbit_index(restrict(q, k))) for k in range(3)))

    def test_forbidden_squares(self):
        squares = {multiply(p, p) for p in SIGNED}
        self.assertFalse(any(p in squares for p, r in TYPES.items() if r in ('U', 'W')))
        for p, r in TYPES.items():
            d = cycle_type(p[:8])
            if r in {'Lv', 'Fv', 'P', 'Q'}:
                self.assertIn(1, d)
            else:
                self.assertTrue(all(e % 2 == 0 for e in d))

    def test_remaining_indices(self):
        profiles = list(special_values())
        self.assertTrue(profiles)
        self.assertTrue(all(set(seq[3:]) <= {'P', 'Q'} for seq in profiles))
        sign_cases = [s for s in profiles if
                      [k for k, r in enumerate(s) if int(ROWS[r][-1][0]) % 2] == [0, 2]]
        self.assertEqual(sign_cases, [('Fv', 'Lj', 'U', 'Q')])

    def test_base_changes(self):
        cases = list(map(example, CASES))
        self.assertEqual(cases[0], (('Lj', 'U', 'Q', 'Fv'),
                         [(192, (16, 6), (True, True, False, False)),
                          (96, (16, 6), (False, True, False, False))]))
        self.assertEqual(cases[1], (('Fv', 'Fj', 'W'),
                         [(192, (16, 6), (False,)*3)]*2))

    def test_signed_composition(self):
        for case in CASES:
            for r in case:
                g = permutation(r)
                self.assertEqual(tuple(i+1 if i < 4 else 3-i for i in g[:4]), r)
            row = (1, 2, 3, 4)
            for g in reversed(case):
                row = tuple(g[abs(e)-1]*(1 if e > 0 else -1) for e in row)
            self.assertEqual(permutation(row), IDENTITY)


if __name__ == '__main__':
    unittest.main()
