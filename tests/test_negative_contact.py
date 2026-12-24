"""Examples for the specializations and unordered characteristic foliations."""
from fractions import Fraction
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from negative_contact import birational_pair, contact_surface, local_class, resonant_arc


class ContactTests(unittest.TestCase):
    def test_surface(self):
        self.assertEqual(contact_surface(2,1,1),(-3,sp.Rational(25,9),6,2))
        self.assertEqual(contact_surface(sp.I,1,1),(sp.I,0,6,1))
        self.assertEqual(contact_surface(-2,1,0)[1:],contact_surface(2,0,1)[1:])
        self.assertEqual(contact_surface(sp.Rational(1,2),1,0)[0],3)

    def test_birational(self):
        self.assertEqual(birational_pair(2),(Fraction(121,100),Fraction(25,4)))
        self.assertLess(birational_pair(3)[0],birational_pair(2)[0])

    def test_jump(self):
        self.assertEqual(local_class(*resonant_arc(1,1,0,3,0,1,0,1)),(1,False,False,False))
        self.assertEqual(local_class(*resonant_arc(0,1,0,3,0,1,0,1)),(2,False,False,True))
        self.assertEqual(local_class(*resonant_arc(0,0,0,0,0,0,0,0)),(1,True,True,True))
        self.assertEqual(local_class((0,0,1),(0,1,0),(1,1,0)),(2,False,False,False))
        self.assertEqual(local_class((0,0,1),(0,1,0),(1,1,1)).period,1)

    def test_invalid(self):
        for m in [0,1,-1,1.25]:
            with self.assertRaises(ValueError):
                contact_surface(m,0,0)
        with self.assertRaises(ValueError):
            birational_pair(1)
        for inputs in [(1,0,1,1,1,0,1),(0,1,1,0,0,1,0),(0,0,0,0,0,1,0)]:
            with self.assertRaises(ValueError):
                resonant_arc(0,*inputs)
