import sys
from pathlib import Path
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
from negative_segre_toric import (action, character, coordinates, equation, group,
                                  marked_sextuple, node_table, toric)


class ToricPairTest(unittest.TestCase):
    def test_group(self):
        g = group()
        self.assertEqual(len({action(w) for w in g}), 16)
        self.assertEqual(set(map(action, g)), set(g))
        self.assertEqual(sum(character(w) == 1 for w in g), 8)
        for w in g:
            self.assertEqual(character(w), character(action(w)))

    def test_swaps(self):
        self.assertEqual(action((1, 0, 3, 2, 5, 4)), (1, 0, 2, 3, 4, 5))
        swaps = {action((1, 0, 3, 2, 4, 5)), action((1, 0, 2, 3, 5, 4))}
        self.assertEqual(swaps, {(0, 1, 4, 5, 2, 3), (0, 1, 5, 4, 3, 2)})

    def test_equation(self):
        equation()
        self.assertEqual(node_table(), {
            ((1, 1, 1), (4, 4, -8, 4, 64)): 4,
            ((1, 2, 0), (0, 16, 0, 0, 0)): 2,
            ((2, 1, 0), (0, 0, 0, 8, 0)): 4})

    def test_simultaneous(self):
        S, b, h, U, w = toric(coordinates([(x, 1) for x in [1, -1, 2, -2, 3, -3]]))
        self.assertEqual(h-S+b+2*U, 0)
        self.assertNotEqual(b, 0)
        self.assertEqual(b*w, S*h**2)

    def test_extra_line(self):
        S, b, h, U, w = toric(coordinates([(1, 1), (-1, 1), (2, 1), (-2, 1),
                                          (0, 1), (1, 0)]))
        self.assertEqual((b, h, w), (0, 0, 0))
        self.assertNotEqual(h-S+b+2*U, 0)

    def test_order_four(self):
        self.assertEqual(marked_sextuple(sp.I), (-16, 0, 0, 0, 0))
        t = sp.Symbol('t')
        self.assertEqual(marked_sextuple(t),
                         (16*t**2, sp.expand(4*(t**2+1)**2), 0, 0, 0))
