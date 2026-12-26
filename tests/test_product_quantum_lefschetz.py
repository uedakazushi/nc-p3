"""Check the finite-field certificate for the quantum K3 pencil."""

import unittest

from computations.product_quantum_lefschetz import (
    PRIME, basis, boundary_gram, coefficients, critical_polynomial, minors,
)


class CriticalSchemeTest(unittest.TestCase):
    def test_dimensions(self):
        self.assertEqual([len(basis(i)) for i in range(5)], [1, 13, 55, 147, 309])

    def test_lattice(self):
        gram = boundary_gram()
        self.assertEqual(gram.det(), 128)
        normal = gram.snf()
        self.assertEqual([normal[i, i] for i in range(11)], [1] * 8 + [4, 4, 8])

    def test_normalization(self):
        entries = coefficients()
        self.assertTrue(all(minors(entries)))
        for (i, j), value in entries.items():
            self.assertEqual(value * entries[j, i] % PRIME, 1)

    def test_boundary_rank_drop(self):
        entries = coefficients(2, 2, 3)
        self.assertEqual(list(minors(entries)).count(0), 2)
        with self.assertRaises(ValueError):
            critical_polynomial(entries)

    def test_exact_polynomial(self):
        f = critical_polynomial(coefficients())
        self.assertEqual(
            [int(c) for c in f.coeffs()],
            [931, 717, 900, 107, 552, 664, 421, 219, 650, 78, 785, 479,
             629, 857, 115, 364, 955, 668, 35, 88, 1],
        )
        self.assertEqual(f.gcd(f.derivative()).degree(), 0)


if __name__ == "__main__":
    unittest.main()
