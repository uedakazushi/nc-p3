import sys
import unittest
from pathlib import Path
from itertools import combinations_with_replacement
import sympy as sp
from flint import nmod_mat

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
import cubic_luroth_period as p
from cubic_luroth_k3 import surface, B, Q, F


class PeriodSpan(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r, cls.b = p.rows()

    def test_full_rank(self):
        self.assertEqual((len(self.r), len(self.b), len(self.r[0])), (390, 45, 140))
        self.assertEqual(nmod_mat(self.r, 101).rank(), 120)
        self.assertEqual(nmod_mat(self.r+self.b, 101).rank(), 140)

    def test_polynomials(self):
        # Independent expansion of one exact form and of the full second variation along F.
        z = B+Q
        f = surface()
        self.assertEqual(F, p.F)
        m = p.basis(1)[11]
        g = sp.prod(i**k for i, k in zip(z, m))
        def coeff(h):
            u = sp.Poly(h, *z)
            return [u.nth(*a) for a in p.basis(2)]
        d = z[0]
        self.assertEqual(self.r[11], coeff(f*(d*g.diff(d)+g)-2*g*d*f.diff(d)))
        self.assertEqual(self.r[41], coeff(f*d*g.diff(z[1])-2*g*d*f.diff(z[1])))
        b = [0]*140
        for row, (i, j) in zip(self.b, combinations_with_replacement(range(9), 2)):
            scalar = F[i]*F[j]*(1 if i == j else 2)
            b = [u+scalar*v for u, v in zip(b, row)]
        self.assertEqual(b, coeff(f**2))

    def test_involution(self):
        gram = sp.Matrix([[0, 3], [3, 2]])
        swap = sp.Matrix([[-1, 0], [3, 1]])
        self.assertEqual(swap.T*gram*swap, gram)
        self.assertEqual(swap**2, sp.eye(2))
        self.assertEqual(gram.det(), -9)
        self.assertEqual({b*(b+3*a) % 3 for a in range(3) for b in range(3)}, {0, 1})


if __name__ == '__main__':
    unittest.main()
