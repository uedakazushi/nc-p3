from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from walsh_period_character import (
    I_GEN, P_GEN, REV, SHIFT, changes, disc, extensions, pair, possible,
    q, quotient, residue, signs, subgroup,
)


class PeriodCharacter(unittest.TestCase):
    def test_isotropic(self):
        self.assertEqual({x for x in disc() if q(x) == 0}, subgroup(4))
        self.assertEqual(list(extensions()), [(1, (2, 2, 16)),
                                              (2, (2, 2, 4)),
                                              (4, (1, 1, 4))])

    def test_gluing(self):
        self.assertIn(P_GEN, disc())
        self.assertEqual(q(P_GEN), 4)
        self.assertEqual(pair(P_GEN, I_GEN) % 16, 0)
        classes = {min(residue(a*sp.Matrix(P_GEN)+sp.Matrix(y)) for y in subgroup(4))
                   for a in range(4)}
        self.assertEqual(len(classes), 4)
        self.assertEqual(quotient(), classes)

    def test_signs(self):
        self.assertEqual(signs(SHIFT), (1, 1))
        self.assertEqual(signs(REV), (1, -1))
        self.assertEqual(signs(-sp.eye(3)), (-1, -1))
        self.assertEqual(changes(), {(s, t): 4 for s in (-1, 1) for t in (-1, 1)})

    def test_character(self):
        self.assertEqual(possible(), [(2, 6)])
