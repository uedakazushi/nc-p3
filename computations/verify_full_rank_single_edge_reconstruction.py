"""Check contact quartics and their Jacobian sections at all four marked edges."""
import numpy as np
import sympy as sp

from verify_finite_edge_contact_quartics import PRIME, monomials, plane_equations, reduce_mod
from verify_klein_elliptic_completion import rational_example


def exponents(degree):
    return [(i, j, k, degree-i-j-k) for i in range(degree+1)
            for j in range(degree-i+1) for k in range(degree-i-j+1)]


def residue(value):
    return int(value.p) * pow(int(value.q), -1, PRIME) % PRIME


def check_jacobian(tables, linear_slice):
    """The six ambient partials restrict to cubics generating all quintics on P^3."""
    xs = sp.symbols('s:4')
    coefficients = np.einsum('aij,ak->ijk', tables, linear_slice) % PRIME
    matrix = sp.Matrix(4, 4, lambda i, j: sum(int(c)*x for c, x in zip(coefficients[i,j], xs)))
    cofactors = [[sp.Poly((-1)**(i+j)*matrix.minor_submatrix(i,j).det(), *xs, modulus=PRIME)
                  for j in range(4)] for i in range(4)]
    quintics = {term: i for i, term in enumerate(exponents(5))}
    quadrics = exponents(2)
    products = np.zeros((6*len(quadrics), len(quintics)), dtype=np.int64)
    for position, table in enumerate(tables):
        partial = sum((int(table[i,j])*cofactors[i][j] for i in range(4) for j in range(4)),
                      sp.Poly(0, *xs, modulus=PRIME))
        for j, multiplier in enumerate(quadrics):
            for term, coefficient in partial.terms():
                target = tuple(a+b for a, b in zip(term, multiplier))
                products[position*len(quadrics)+j, quintics[target]] = int(coefficient) % PRIME
    assert len(reduce_mod(products)[1]) == 56


def main():
    w, opposite, reverse = rational_example()
    assert opposite.rank() == 16
    nodes = np.array([(1, i, j, k) for i, j, k, _ in exponents(4)], dtype=np.int64)
    assert len(reduce_mod(monomials(nodes, 4))[1]) == 35
    linear_slice = np.random.default_rng(365).integers(20, size=(6,4))
    assert len(reduce_mod(linear_slice)[1]) == 4
    for edge in (w, reverse, w.T, reverse.T):
        basis = np.array([[residue(entry) for entry in column] for column in edge.columnspace()],
                         dtype=np.int64).reshape(6,4,4)
        # Odd slots interchange factors, so check both orientations.
        left = plane_equations(basis, nodes, nodes)
        right = plane_equations(basis.transpose(0,2,1), nodes, nodes)
        for equations in (left, right, np.vstack((left, right))):
            assert len(reduce_mod(equations)[1]) == 125
        check_jacobian(basis, linear_slice)
    print("PASS: four slots, contact ranks 125 on both sides and jointly; Jacobian quintic ranks 56.")


if __name__ == '__main__':
    main()
