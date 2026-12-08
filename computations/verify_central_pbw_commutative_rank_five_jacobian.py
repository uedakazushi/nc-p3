"""Check the linear Jacobian map and the three rank-five pencil representatives."""

from itertools import combinations

from sympy import Matrix, Poly, expand, hessian, symbols

from verify_central_pbw_commutative_jacobian_limits import (
    SYMMETRIC_PAIRS, VARIABLES, brackets,
)


def coefficient_column(graph, monomials):
    result = []
    for polynomial in graph:
        expanded = Poly(polynomial, *VARIABLES)
        result.extend(expanded.coeff_monomial(monomial) for monomial in monomials)
    return Matrix(result)


def check():
    x, y, z, w = VARIABLES
    monomials = [VARIABLES[i]*VARIABLES[j] for i,j in SYMMETRIC_PAIRS]
    matrix = Matrix.hstack(*[
        coefficient_column(brackets(first, second), monomials)
        for first, second in combinations(monomials, 2)
    ])
    assert matrix.shape == (60, 45)
    assert matrix.rank() == 45

    a,b = symbols("a b")
    for t,v in ((0,0), (0,1), (1,0)):
        first = x*y - t*x*x/2
        second = -y*w + z*z/2 - v*x*x/2
        graph = brackets(first, second)
        assert graph == [0,x*y,x*z,-y*y+t*x*y,-y*z+t*x*z,-y*w+t*x*w+v*x*x]
        assert coefficient_column(graph, monomials).reshape(6,10).rank() == 5
        pencil = hessian(a*first+b*second, VARIABLES)
        assert expand(pencil.det()) == expand(b**3*(a*t+b*v))
        if t:
            assert hessian(first, VARIABLES).rank() == 2
        if v:
            assert hessian(first, VARIABLES).rank() == 2
        if not t and not v:
            assert hessian(second, VARIABLES).rank() == 3
            assert hessian(first, VARIABLES).col_join(hessian(second, VARIABLES)).rank() == 4


if __name__ == "__main__":
    check()
    print("Jacobian injection and the three rank-five pencil types verified.")
