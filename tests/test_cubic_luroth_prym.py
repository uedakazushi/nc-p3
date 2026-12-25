import sys
from pathlib import Path
import unittest
from flint import nmod_mat

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
import cubic_luroth_prym as p


class PrymLie(unittest.TestCase):
    def test_generators(self):
        n = 8
        j = p.zero(n)
        for i in range(n):
            p.insert(j, i, i, nmod_mat([[0, 1], [1, 0]], 2))
        for a in p.generate(n):
            self.assertEqual(a*a, p.zero(n))
            self.assertEqual(j*a, a.transpose()*j)

    def test_brackets(self):
        for i, b in enumerate(p.brackets(8)):
            one = p.zero(8)
            p.insert(one, i, i, nmod_mat([[1, 0], [0, 1]], 2))
            self.assertEqual(b, one)

    def test_rank(self):
        for n in (3, 4, 8):
            d = n*(2*n+1)
            self.assertEqual(p.dimensions(n), (15*n*(n-1)//2, d-1, d))


if __name__ == '__main__':
    unittest.main()
