"""Minimal fields and six relations for a cyclic five-action."""
from importlib.util import find_spec
from pathlib import Path
import sys
import unittest

from sympy import Rational, sqrt

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
if find_spec('flint'):
    import cyclic_unmarked as cy
    import verify_cyclic_unmarked as check


@unittest.skipUnless(find_spec('flint'), 'requires python-flint')
class CyclicFieldTests(unittest.TestCase):
    def test_domain(self):
        for s in (0, 1, '0/17', 2.5, sqrt(5)):
            with self.assertRaises(ValueError):
                cy.translation_degree(s)

    def test_degree(self):
        cases = {1: (11, 5, 16, '11/31', 19**2),
                 2: (-1, '-16/9', 4, 19, '1/4'),
                 4: (2, -3, '2/19')}
        for d, params in cases.items():
            for s in params:
                self.assertEqual(cy.translation_degree(s), d)
        self.assertIsNone(cy.norm_element(2))

    def test_norm(self):
        for s in ('-16/9', '5/11', '1/4', '1/19', '-19/4'):
            d, a = cy.norm_element(s)
            self.assertEqual(cy._product(*cy._conjugates(a)), Rational(s))
            self.assertEqual(d == 1, cy.translation_degree(s) == 1)

    def test_frame(self):
        check.frame()
        check.local()
        self.assertEqual(cy.models(16)['group'], 'S5')
        self.assertEqual(cy.models(2)['group'], 'F20')

    def test_exceptions(self):
        for s in (16, Rational(-16, 9)):
            check.exceptional(s)
        for s in (11, 1, 0, 16.0):
            with self.assertRaises(ValueError):
                cy.exceptional_models(s)
        self.assertNotIn('extra', cy.models(2))

    def test_model(self):
        check.compare(4, 2)
