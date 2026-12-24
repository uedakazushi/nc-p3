import unittest

from sympy import Matrix

from computations.walsh_lattice import bound, check_bounds, examples, obstructions


class WalshLatticeTests(unittest.TestCase):
    def test_exceptional_chains(self):
        a1, a3, odd, even = list(examples())
        self.assertEqual(a1, ("A1", 6, (2, -2), 18))
        self.assertEqual(a3, ("A3", -10, (2, -1, -1, -1), 16))
        self.assertFalse(odd[-1])
        self.assertEqual(even[-1], [("isotropic", 2, (0, 1)), ("isotropic", 2, (1, 0))])

    def test_obstructions(self):
        gram = Matrix([[0, 1], [1, 0]])
        self.assertIn(("isotropic", 1, (0, 1)), obstructions(gram, (1, 2), [], (2, 0), 6))
        self.assertEqual(obstructions(Matrix.diag(4, -2), [1, 0], [[[0, 1]]], (0, 1), 2),
                         ["global", ("local", 0)])

    def test_stability(self):
        self.assertEqual([bound(1, i) for i in range(9)], [1, 0, 0, 1, 3, 3, 5, 7, 9])
        self.assertEqual([bound(2, -i) for i in range(9)], [0, 0, 0, 0, 1, 1, 2, 3, 4])
        self.assertEqual(check_bounds(), [(((3, 8),), ((3, 8),))])
