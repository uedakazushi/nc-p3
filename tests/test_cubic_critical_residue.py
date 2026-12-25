from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from cubic_critical_residue import leading, sample, differential


class CriticalResidue(unittest.TestCase):
    def test_polarization(self):
        self.assertEqual(leading(), (sp.zeros(3, 1), 0))

    def test_residue(self):
        rows = list(sample())
        self.assertEqual(len({v for v, _, _ in rows}), 8)
        mat = sp.Matrix([[1, x, y, z, y*z, z*x, x*y, -x*y*z]
                         for _, (x, y, z), _ in rows])
        self.assertNotEqual(mat.det(), 0)
        residues = sp.Matrix([1/h.det() for _, _, h in rows])
        self.assertEqual(mat.T*residues, -sp.eye(8)[:, 7])
        self.assertEqual(sum(v/h.det() for v, _, h in rows), 0)

    def test_differential(self):
        d, p = differential()
        self.assertEqual((d.degree(), p.degree(), p.gcd(d).degree()), (8, 5, 0))
        for v, _, h in sample():
            self.assertEqual(p.eval(v)/d.diff().eval(v), 1/h.det())
