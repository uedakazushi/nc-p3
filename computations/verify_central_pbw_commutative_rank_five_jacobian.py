"""Check the linear Jacobian map and the rank-four and rank-five pencil representatives."""

from itertools import combinations

from sympy import Matrix, Poly, expand, hessian, symbols

from verify_central_pbw_commutative_jacobian_limits import (
    SYMMETRIC_PAIRS, VARIABLES, brackets, quadratic_center,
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


def check_rank_four():
    x, y, z, w = VARIABLES
    first, second = x*x+y*y, x*z+2*y*w
    graph = brackets(first, second)
    monomials = [VARIABLES[i]*VARIABLES[j] for i, j in SYMMETRIC_PAIRS]
    matrix = coefficient_column(graph, monomials).reshape(6, 10).T
    assert matrix.nullspace() == [
        Matrix([1, 0, 0, 0, 0, 0]),
        Matrix([0, 0, -2, 1, 0, 0]),
    ]
    assert quadratic_center(graph) == [first, second/2]
    operator = hessian(second, VARIABLES).inv()*hessian(first, VARIABLES)
    assert operator.rank() == 2 and operator**2 == Matrix.zeros(4)
    a, b = symbols("a b")
    assert hessian(a*first+b*second, VARIABLES).det().expand() == 4*b**4


def check_rank_three():
    x, y, z, w = VARIABLES
    monomials = [VARIABLES[i]*VARIABLES[j] for i, j in SYMMETRIC_PAIRS]
    for last in (w*w, 2*x*w):
        graph = brackets(x*x, y*y+z*z+last)
        assert graph[:3] == [0, 0, 0]
        expected_yz = 4*x*w if last == w*w else 4*x*x
        assert graph[3:5] == [expected_yz, -4*x*z]
        assert graph[5] == 4*x*y
        assert coefficient_column(graph, monomials).reshape(6, 10).rank() == 3

    ternary_pencils = [
        (x*x+y*y+z*z, y*y+2*z*z),
        (2*x*y+z*z, y*y+z*z),
        (2*x*z+y*y, 2*y*z),
        (x*y, x*z),
    ]
    for first, second in ternary_pencils:
        graph = brackets(first, second)
        assert [graph[i] for i in (0, 1, 3)] == [0, 0, 0]
        assert coefficient_column(graph, monomials).reshape(6, 10).rank() == 3


if __name__ == "__main__":
    check()
    check_rank_four()
    check_rank_three()
    print("Jacobian injection and the rank-three through rank-five pencil types verified.")
