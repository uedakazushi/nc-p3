"""Check the tuple enumeration and its relative homology coordinates."""

import unittest

from computations.verify_contact_hesse import (
    ASL, CENTRALIZER, POSITIVE, T, affine, braids, classes, conj, group, inv,
)


class TestContactHesse(unittest.TestCase):
    def test_class(self):
        self.assertEqual((len(ASL), len(CENTRALIZER), len(POSITIVE)), (216, 18, 12))
        self.assertNotIn(inv(T), POSITIVE)
        both = POSITIVE | {inv(g) for g in POSITIVE}
        self.assertEqual(both, {g for g in ASL if sum(i == j for i, j in enumerate(g)) == 3})

    def test_braids(self):
        rows = classes()
        self.assertEqual(len(rows), 9)
        moves = braids(rows)
        self.assertEqual([list(m) for m in moves], [
            [8, 0, 2, 3, 4, 7, 5, 6, 1],
            [6, 4, 0, 3, 5, 1, 2, 7, 8],
            [0, 1, 4, 2, 3, 6, 7, 5, 8],
        ])
        labeling = bytes([4, 7, 3, 0, 6, 8, 5, 2, 1])
        generators = [conj(labeling, m) for m in moves]
        self.assertEqual(generators, [
            affine(1, -1, 0, 1, 0, 0),
            affine(1, 0, 1, 1, 0, 0),
            affine(1, -1, 0, 1, 1, 0),
        ])
        self.assertEqual(group(generators), ASL)
