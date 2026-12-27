"""Finite verifications for the Igusa marked-node covers."""
import unittest
from collections import Counter
from computations.verify_igusa_marked_nodes import (
    FORMS, MATCHINGS, PENTADS, functor_words, intersections, kernels,
    ratio_span, residual,
)


class IgusaMarkedNodes(unittest.TestCase):
    def test_all_choices(self):
        self.assertEqual((len(MATCHINGS), len(PENTADS), len(FORMS)), (15, 6, 512))
        self.assertEqual(len(functor_words()), 32)

    def test_residual_support_and_residues(self):
        self.assertEqual(residual(), {(0, 0): 1, (6, 9): 10, (8, 12): 15, (10, 15): 6})

    def test_projection_to_five_signs(self):
        self.assertEqual({(i, j, len(k)) for i, j, k in kernels()}, {(256, 16, 32)})

    def test_two_and_three_pentads(self):
        self.assertEqual(intersections(), (Counter({32: 6}), Counter({4: 15}), Counter({1: 20})))

    def test_all_sixty_cross_edges_per_pentad(self):
        self.assertEqual(ratio_span(), Counter({16: 6}))
