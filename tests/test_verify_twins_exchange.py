"""Exact arithmetic for the swap and its six interior branch points."""
import unittest
from sympy import symbols

from computations.verify_twins_exchange import (
    chord_residues,
    level_curve,
    plane_residues,
)


class TestTwinsExchange(unittest.TestCase):
    def test_chords(self):
        self.assertEqual(chord_residues(), (0,)*3)

    def test_plane(self):
        self.assertEqual(plane_residues(), (0,)*6)

    def test_branch(self):
        s = symbols("s")
        self.assertEqual(level_curve(), 5*10**24*s**4*(s-2)**4*(s+2)**4)
