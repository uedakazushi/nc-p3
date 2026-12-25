"""Check the integral relation, minors and the local two-form on the resolution."""
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from quantum_diagonal import stabilizers, lattice, intersection


class DiagonalTest(unittest.TestCase):
    def test_orbits(self):
        self.assertEqual(stabilizers(), (4, 12, 3))

    def test_lattice(self):
        rank, det, rel = lattice()
        self.assertEqual((rank, det), (19, 8192))
        v = sp.Matrix([1, -1, -1, -1]+[2, 1, 1, 1]*4)
        self.assertEqual(rel, v.T)
        self.assertEqual(intersection()*v, sp.zeros(20, 1))

    def test_form(self):
        u, v = sp.symbols('u v')
        jac = sp.Matrix([u**4, v/u]).jacobian([u, v])
        self.assertEqual(sp.cancel(jac.det()*v/(4*u)), u*v)
