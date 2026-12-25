from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from reflection_pair_image import addition_check, kummer, quarters


class PairImage(unittest.TestCase):
    def test_addition(self):
        self.assertTrue(addition_check())

    def test_square(self):
        # The second iterate on a pair doubles both points.
        import sympy as sp
        x, y, u, v = sp.symbols("x y u v")
        a, b, c = kummer(*kummer(1, -x-y, x*y, u, v), u, v)

        def double(x):
            d = 4*(x**3+u*x+v)
            return (3*x*x+u)**2-2*x*d, d

        p, q = double(x)
        r, s = double(y)
        self.assertEqual(sp.expand(a-q*s), 0)
        self.assertEqual(sp.expand(b+p*s+q*r), 0)
        self.assertEqual(sp.expand(c-p*r), 0)

    def test_square_curve(self):
        for n in range(2, 28):
            for b, multiplicity in quarters(n):
                self.assertEqual(2*b, multiplicity)
                self.assertEqual(n % b, 0)
        self.assertEqual(set(quarters(5)), {(5, 10), (1, 2)})
        self.assertEqual(set(quarters(7)), {(1, 2)})


if __name__ == "__main__":
    unittest.main()
