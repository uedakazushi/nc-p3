"""Verify the rank-four arithmetic reductions with a=0 and b nonzero."""

from sympy import Matrix, expand, linsolve, symbols

from verify_central_pbw_commutative_jacobian_limits import VARIABLES, brackets
from verify_central_pbw_commutative_rank_five_arithmetic import central_matrix
from verify_central_pbw_commutative_rank_five_arithmetic_complete import coefficient_matrix
from verify_central_pbw_commutative_rank_five_remaining_weights import A, P, Q, R, H, K, M, N
from verify_central_pbw_commutative_rank_six_all_weights import (
    a, b, c, d, e, f, g, h, s, contains, equations, graph,
)


def check_overlaps():
    chart = graph((0, 1, 2, 3))
    common = {a: 0, b: 1, c: 0, e: 0, g: 0, s: 0, P: 0}
    T, S = symbols("a0300 a1300")
    shared = [R-2*A, M, N, h]
    contains(equations(chart, {**common, f: -1, d: 0}, range(10)), shared + [
        T+K, H-K, S+A*K, K*(Q-A*A),
    ])
    contains(equations(chart, {**common, f: 0}, range(10)), shared + [
        H-Q*d, 2*T+H+K, S+A*H, Q*(H+K)-2*H*A*A,
    ])


def check_centers():
    x, y, z, w = VARIABLES
    U, V, W = symbols("U V W")
    first = [
        0, x*y+A*x*x, -K*x*x, -y*y+A*A*x*x, K*(x*y-A*x*x),
        -y*w+2*A*x*w+K*x*z+U*x*x+V*x*y+W*y*y,
    ]
    second = [
        0, x*y+A*x*x, d*(y*y-A*A*x*x), Q*x*x, Q*d*(x*y-A*x*x),
        y*w+2*A*x*w+d*(2*A*A-Q)*x*z+U*x*x+V*x*y+W*y*y,
    ]
    p = Matrix(symbols("p:10"))
    for commutators, rows, obstruction, jacobian, substitution in (
        (first, [4,5,6,38,1,29,33,24], 27,
         brackets(x*y-A*x*x/2, -U*x*x/2-K*x*z-A*x*w+W*y*y/2-y*w),
         {V: -A*W}),
        (second, [5,6,41,10,31,29,4,30,27], None, None, None),
        ([expand(v.subs(A,0)) if hasattr(v,"subs") else v for v in second],
         [5,6,12,10,31,4,30,27], 26,
         brackets(y*y-Q*x*x, -V*x*x/4-W*x*y/2-x*w/2+d*y*z/2),
         {A: 0, U: Q*W}),
    ):
        center = central_matrix(coefficient_matrix(commutators))
        ordered = list(p)
        ordered[3], ordered[5] = ordered[5], ordered[3]
        (values,) = linsolve([(center*p)[i] for i in rows], ordered)
        solution = Matrix([dict(zip(ordered, values))[coordinate] for coordinate in p])
        dimension = len(set().union(*(v.free_symbols for v in solution)).intersection(p))
        assert dimension == (1 if obstruction is None else 2)
        if obstruction is not None:
            residual = expand((center*Matrix(solution))[obstruction])
            expected = (V+A*W)*p[6] if commutators is first else (U-Q*W)*p[3]
            assert residual == expand(expected)
            assert all(expand(v-q) == 0 for v, q in zip(
                [v.subs(substitution) if hasattr(v,"subs") else v for v in commutators],
                jacobian,
            ))


if __name__ == "__main__":
    check_overlaps()
    check_centers()
    print("Rank-four arithmetic second-pivot reductions verified.")
