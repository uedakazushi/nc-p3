import unittest

from sympy import Matrix

from computations.relative_hurwitz import centralizer, invariants


class TraceRecovery(unittest.TestCase):
    def test_klein_group(self):
        matrices = list(centralizer().values())
        self.assertEqual(Matrix([list(r) for r in matrices]).rank(), 4)
        for a in matrices:
            for b in matrices:
                self.assertTrue(a*b in matrices or -a*b in matrices)

    def test_reflection(self):
        self.assertEqual(invariants(8), (21, 6, 5, 4))

    def test_first_case(self):
        self.assertEqual(invariants(5), (6, 3, 2, 1))
