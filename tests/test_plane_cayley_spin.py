from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
import plane_cayley_spin as p


class SpinBundle(unittest.TestCase):
    def test_modification(self):
        a, b, c = p.modification()
        self.assertEqual(a.det(), p.t**2)
        self.assertEqual(b, p.t*sp.eye(4))
        self.assertEqual(c, sp.eye(4))

    def test_reduced_quartics(self):
        self.assertEqual(p.node(), (3, 6, 2, 4))
        self.assertEqual(sp.factor(p.LINES.det()), p.u*p.v*p.w*(p.u+p.v+p.w))

    def test_transverse(self):
        s, t = p.s, p.t
        self.assertTrue(p.transverse(p.NODE, (s*s+t*t, s*t, t*t)))
        self.assertFalse(p.transverse(p.NODE, (s*s, s*t, t*t)))
        self.assertTrue(p.transverse(p.LINES, (s*s-t*t, 10*(s*s+t*t), 2*s*t)))


if __name__ == '__main__':
    unittest.main()
