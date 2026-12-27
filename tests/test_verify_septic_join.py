"""Exact identities for the elliptic quotients of the matched sextic."""
import unittest

from computations.verify_septic_join import elliptic_models, gluing, matched_pairs


class TestEllipticJoin(unittest.TestCase):
    def test_matched_pairs(self):
        self.assertEqual(matched_pairs(), (0,)*12)

    def test_elliptic_models(self):
        self.assertEqual(elliptic_models(), (0,)*4)

    def test_gluing(self):
        self.assertEqual(gluing(), (0,)*5)
