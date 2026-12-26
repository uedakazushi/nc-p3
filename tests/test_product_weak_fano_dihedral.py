import unittest

from computations.product_weak_fano_dihedral import ORIENTATIONS, resolution_orbits


class LinkedFlagOrbits(unittest.TestCase):
    def test_counts(self):
        for period, counts in [(1, [6, 4, 4]), (2, [10, 5, 7]), (4, [16, 8, 10])]:
            self.assertEqual(
                [len(resolution_orbits(period, r)) for r in (None, 0, 1)], counts
            )

    def test_partition_and_cycles(self):
        for period in (1, 2, 4):
            for r in (None, 0, 1, 2, 3):
                orbits = resolution_orbits(period, r)
                self.assertCountEqual((w for group in orbits for w in group), ORIENTATIONS)
                self.assertEqual(
                    sum(any(len(set(w)) == 1 for w in group) for group in orbits),
                    2 if r is None else 1,
                )

    def test_reflection_by_vertex_permutation(self):
        for r in range(4):
            orbits = resolution_orbits(4, r)
            for group in orbits:
                for word in group:
                    arrows = {
                        (i, (i + 1) % 4) if forward else ((i + 1) % 4, i)
                        for i, forward in enumerate(word)
                    }
                    moved = {((r + 1 - i) % 4, (r + 1 - j) % 4) for i, j in arrows}
                    other = tuple(int((i, (i + 1) % 4) in moved) for i in range(4))
                    self.assertEqual(group, {word, other})

    def test_invalid(self):
        for data in ((0, None), (3, 0), (1, 4)):
            with self.assertRaises(ValueError):
                resolution_orbits(*data)
