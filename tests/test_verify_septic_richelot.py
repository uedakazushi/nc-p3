"""Check the coefficient identities without specializing the branch points."""
import unittest

from computations.verify_septic_richelot import dual_forms, involution, reflection, roots


class TestRichelot(unittest.TestCase):
    def test_dual_and_wronskian(self):
        self.assertEqual(dual_forms(), (0,)*3)

    def test_symmetric_square(self):
        self.assertEqual(involution(), (0,)*14)

    def test_common_roots(self):
        self.assertEqual(roots(), 0)

    def test_reflection_minors(self):
        self.assertEqual(reflection(), (0,)*13)
