import unittest
import sympy as sp
from computations import negative_kummer_pencil as kummer


class KummerPencil(unittest.TestCase):
    def test_group(self):
        self.assertEqual([sp.cancel(e) for e in kummer.checks()], [0]*5)

    def test_blowups(self):
        self.assertFalse(any(h.has(sp.Float) for h in kummer.boundary()))
        k = kummer.k
        for special, expected in zip(kummer.boundary(),
                                     [1, 1-k/4, 1-k/4, -(k-1)**2/(4*k)]):
            self.assertEqual(sp.cancel(special-expected), 0)

    def test_trace(self):
        z = kummer.z
        f = z/(1-z)**2
        self.assertEqual(sp.cancel(kummer.coordinates(1+4*f)[0]+z+1/z), 0)
        self.assertEqual(sp.cancel(kummer.coordinates(-4*f)[1]-z-1/z), 0)
        self.assertEqual([sp.limit(h, kummer.U, sp.oo)
                          for h in kummer.coordinates(kummer.U)], [-2, 2])

    def test_sign(self):
        q, g = sp.symbols('q g', nonzero=True)
        for b, N in ((1, 0), (-1, 0), (q, 1), (-q, 1)):
            self.assertEqual(sp.cancel((-b/q**N)*(-b*g/q**N)-g), 0)
        self.assertEqual(sp.cancel(kummer.diagonal()-kummer.D-1/kummer.D), 0)
