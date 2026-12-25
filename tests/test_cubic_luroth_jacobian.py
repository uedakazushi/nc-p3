from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
import cubic_luroth_jacobian as j


class IndexThree(unittest.TestCase):
    def test_kernel(self):
        for d in range(-6, 7):
            c, k, ns, ker = j.lattices(d)
            self.assertEqual(abs(k.det()), 3)
            self.assertEqual(c.T*j.U*k, sp.Matrix([[3, 0]]))
            self.assertEqual(c.dot(j.U*c), 2*d)
            self.assertEqual(ns.det(), -9)
            self.assertEqual(ker.det(), -9)

    def test_discriminants(self):
        for d in range(3):
            c, k, ns, ker = j.lattices(d)
            a = j.discriminant(ker)
            self.assertEqual(len(a), 9)
            self.assertEqual(j.exponent(a), 9 if d else 3)
            self.assertTrue(j.match(ns, ker))

    def test_degree_three(self):
        for d in range(-21, 22):
            self.assertEqual(len(j.square_two(d)), int(d % 3 == 1))
            if d % 3 == 1:
                h = sp.Matrix([(1-d)//3, 1])
                g = j.lattices(d)[2]
                self.assertEqual(h.dot(g*h), 2)
                self.assertEqual((g*h)[0], 3)


if __name__ == '__main__':
    unittest.main()
