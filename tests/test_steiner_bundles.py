import sys
import unittest
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from steiner_bundles import (  # noqa: E402
    cyclic_web, incidence, normal_rank, prolongation, quantum, second_powers, spans_quintics, web_system,
)


class TestSteiner(unittest.TestCase):
    def test_diagonal(self):
        self.assertEqual(prolongation(quantum(-1)).to_DM().rank(), 79)
        self.assertEqual(normal_rank(quantum(-1)), 21)
        with self.assertRaises(ValueError):
            normal_rank(quantum(1))

    def test_common_position(self):
        system = quantum(7)
        self.assertEqual(incidence(system, [m.T for m in system]), (20, 4))
        self.assertNotEqual(incidence(system, quantum(3)), (20, 4))

    def test_independence(self):
        forms = quantum(-3)
        forms[-1] = forms[0]
        with self.assertRaises(ValueError):
            prolongation(forms)

    def test_flip_sign(self):
        self.assertEqual(second_powers(quantum(-1)), (4, 0))
        self.assertEqual(second_powers(quantum(1)), (0, 4))

    def test_base_locus(self):
        self.assertFalse(spans_quintics(cyclic_web(sp.Rational(-1, 2))))
        self.assertTrue(spans_quintics(cyclic_web(-1)))
        self.assertEqual(normal_rank(web_system(cyclic_web(-1))), 21)
