from itertools import product
import unittest

import sympy as sp

from computations import twisted_kernel_lattices as K


class TwistedKernel(unittest.TestCase):
    def test_primitive(self):
        for a, b in product(range(2), repeat=2):
            T = K.graph(a, b)
            self.assertTrue(all(x.is_Integer for x in T))
            self.assertEqual(K.index(T), 1)
            self.assertEqual(K.index(K.algebraic(a, b)), 1)

    def test_pairing(self):
        self.assertEqual(K.G.det(), -1)
        for a, b in product(range(2), repeat=2):
            T, N = K.graph(a, b), K.algebraic(a, b)
            self.assertEqual(T.T*K.G*N, sp.zeros(2, 4))
            self.assertEqual(K.gram(T).det(), abs(K.gram(N).det()))
            self.assertEqual(abs(T.row_join(N).det()), K.gram(T).det())

    def test_square_norms(self):
        self.assertEqual(K.gram(K.graph(0, 0)), 2*sp.eye(2))
        self.assertEqual(K.gram(K.graph(1, 1)), 4*sp.eye(2))
        for a in range(2):
            self.assertEqual(K.gram(K.graph(a, 1-a)), sp.diag(2, 8))

    def test_integral_shift(self):
        x, y, u, v = sp.symbols("x y u v")
        E = K.exponential(-x, -y, -u, -v)
        self.assertEqual(sp.expand(E.T*K.G*E), K.G)
        for a, b in product(range(2), repeat=2):
            for i, (s, t) in enumerate(K.char_basis(a, b)):
                z = -sp.Rational(a*s+b*t, 2) - s*(x+y)-t*(u+v)
                self.assertEqual((E*K.graph(a, b))[5, i], sp.expand(z))
