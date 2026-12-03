"""Exact linear-algebra obstruction to two consecutive full arrow evaluations.

The specimen is the standard rational twenty-point companion. This only tests
the composition and its relations; the all-iterate implication uses the proof.
"""
from itertools import product
from math import comb

from sympy import Matrix, expand_func, expand, eye, kronecker_product, binomial, symbols

from verify_twenty_point_companion import gram_half


def main():
    relations = gram_half(1)
    assert relations.shape == (6, 16) and relations.rank() == 6
    # Columns are the dual of the two-step path quotient, i.e. concatenated
    # full evaluations cannot use any vector outside this nullspace.
    allowed = Matrix.hstack(*relations.nullspace())
    assert allowed.shape == (16, 10) and relations*allowed == Matrix.zeros(6, 10)
    for dimension in (1, 2, 3):
        assert kronecker_product(relations, eye(dimension)).rank() == 6*dimension
    assert all(not (n2 == 16*n0 and n2 <= 10*n0) or n2 == n0 == 0
               for n0, n2 in product(range(17), repeat=2))
    cartan = Matrix(4, 4, lambda j,i: comb(3+j-i, 3))
    action = -cartan*cartan.inv().T
    z = symbols("z")
    values = Matrix([binomial(z+j, 3) for j in range(4)])
    shifted = Matrix([binomial(z+4+j, 3) for j in range(4)])
    assert all(expand(expand_func(f)) == 0 for f in action*values-shifted)
    print("PASS all-iterate Euler shift for the indecomposable left columns")
    print("PASS two-step evaluations: quotient rank 10, codimension 6 per vector")


if __name__ == "__main__":
    main()
