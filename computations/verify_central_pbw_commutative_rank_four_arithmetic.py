"""Verify the rank-four arithmetic reductions with a=0 and b nonzero."""

from sympy import Matrix, expand, linsolve, symbols

from verify_central_pbw_commutative_jacobian_limits import VARIABLES, brackets
from verify_central_pbw_commutative_rank_five_arithmetic import central_matrix, pivot_minor
from verify_central_pbw_commutative_rank_five_arithmetic_complete import coefficient_matrix
from verify_central_pbw_commutative_rank_five_remaining_weights import A, P, Q, R, H, K, M, N, J
from verify_central_pbw_commutative_rank_six_all_weights import (
    a, b, c, d, e, f, g, h, s, alpha, beta, gamma, delta, epsilon, contains, equations, graph,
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


def check_third_pivot():
    chart = graph((0, 1, 2, 3))
    fixed = {a: 0, b: 0, A: 1}
    contains(equations(chart, {**fixed, d: 1, e: 0, f: 0, Q: 0}, range(10)), [
        P, c+2*g, h, H, M, symbols("a1300"),
    ])
    fixed.update({c: 0, d: 0, e: 0, f: 0, g: 0, symbols("a0300"): 0})
    contains(equations(chart, fixed, range(10)), [
        R-P-2, K+Q*s, H-Q*s, M-P*s, N+(2*P+1)*s, h, symbols("a1300"),
    ])

    x, y, z, w = VARIABLES
    U, V, W = symbols("U V W")
    commutators = [
        0, x*x, x*y, P*x*y+Q*x*x, Q*x*y+P*y*y,
        (P+2)*x*w-Q*x*z-(2*P+1)*y*z+U*x*x+V*x*y+W*y*y,
    ]
    center = central_matrix(coefficient_matrix(commutators))
    p = Matrix(symbols("p:10"))
    rows = [2,3,6,4,0,1,27,23]
    (solution,) = linsolve([(center*p)[i] for i in rows], list(p))
    assert set().union(*(v.free_symbols for v in solution)).intersection(p) == {p[1], p[5]}
    residual = center*Matrix(solution)
    assert expand(residual[26]) == expand(-(P+1)*p[5])
    assert expand(residual[24].subs({P:-1})) == expand(-(V+Q*W)*p[5])
    jacobian = brackets(x*y-Q*x*x/2, -U*x*x/2-x*w+W*y*y/2+y*z)
    assert all(expand(v-q) == 0 for v, q in zip(
        [v.subs({P:-1,V:-Q*W}) if hasattr(v,"subs") else v for v in commutators],
        jacobian,
    ))


def check_two_zero_commutators():
    chart = graph((0, 1, 2, 3))
    common = {a: 0, b: 0, A: 0}
    contains(equations(chart, common, (2,)), [c*e, c*f+d*e, d*f])
    for leading in ({c: 1}, {c: 0, d: 1}):
        normalized = {**common, **leading, e: 0, f: 0}
        contains(equations(chart, normalized, range(10)), [P, Q])

    common.update({c: 0, d: 0})
    contains(equations(chart, common, range(10)), [e*s, f*s, R*R*s, P-R])
    normalized = {**common, s: 1, e: 0, f: 0, R: 0}
    contains(equations(chart, normalized, range(10)), [P, Q])
    normalized = {**common, s: 0, symbols("a0300"): 1}
    contains(equations(chart, normalized, range(10)), [e, f, P, Q, R])


def check_epsilon_only():
    chart = graph((0, 2, 3, 5))
    fixed = {a: 0, epsilon: 1}
    T = symbols("a0300")
    contains(equations(chart, fixed, range(3)), [b, A-c*e])
    normalized = {**fixed, b: 0, e: 1, g: 0, Q: 0}
    contains(equations(chart, normalized, range(10)), [A, c, d, s, T])

    fixed.update({b: 0, e: 0, g: 0})
    contains(equations(chart, fixed, range(10)), [
        A, P-R, c*Q, c*R, c*f, d*f, d*R+f*s, Q*d-(H+K)*f/2+R*s,
    ])
    fixed.update({c: 0, d: 0})
    contains(equations(chart, fixed, range(10)), [R**3*s, f**2*s, Q*s-(H+K)*R/2])
    contains(equations(chart, {**fixed, s: 0, T: 1}, range(10)), [P, Q, f])


def check_epsilon_with_nonzero_first_pivot():
    chart = graph((0, 2, 3, 5))
    T, S, I = symbols("a0300 a2300 a2301")
    contains(equations(chart, {a: 1, epsilon: 1}, range(3)), [b])
    fixed = {a: 1, epsilon: 1, b: 0, A: 0}
    contains(equations(chart, fixed, range(4)), [f, g+c*e, d*e, P, R])
    zero = {**fixed, e: 0, f: 0, g: 0}
    contains(equations(chart, zero, range(10)), [
        P, R, N, K+Q*c, J+Q*d, I+Q*s, S+Q*T,
    ])
    nonzero = {**fixed, f: 0, g: -c*e, d: 0, P: 0, R: 0, Q: 0, T: 0}
    contains(equations(chart, {**nonzero, s: 1}, range(10)), [2*M-e+1, N+e])
    contains(equations(chart, {**nonzero, s: 0}, range(10)), [H, M, S, I, K, J, N])

    x, y, z, w = VARIABLES
    commutators = [
        x*x, 0, c*x*z, e*x*z,
        (2-e)*x*w+c*(2*e-1)*y*z+z*z+h*x*z, -c*e*z*z,
    ]
    center = central_matrix(coefficient_matrix(commutators))
    assert pivot_minor(center, {c: 1, e: 2, h: 0}) == expand(16*c*c*e*(e-1)**2)
    assert pivot_minor(center.subs(e, 1), {c: 1, h: 1}) == 16*c*c*h
    assert [v.subs({e: 1, h: 0}) if hasattr(v,"subs") else v for v in commutators] == (
        brackets(x*z, x*w-c*y*z-z*z/2)
    )


def check_gamma_exclusion():
    chart = graph((0, 1, 3, 8))
    fixed = {gamma: 1, delta: 0}
    zero = {**fixed, a: 0}
    contains(equations(chart, zero, (0, 1)), [e])
    contains(equations(chart, {**zero, e: 0, alpha: 1}, range(10)), [
        P-b*f, Q-A*f, epsilon-f,
    ])
    zero.update({e: 0, f: 0, epsilon: 0})
    contains(equations(chart, {**zero, alpha: 0}, range(10)), [
        R-2*A, R*h, b*b*h,
    ])
    contains(equations(chart, {**zero, alpha: 1}, range(10)), [h])

    nonzero = {a: 1, gamma: 1}
    contains(equations(chart, nonzero, (0, 1)), [alpha, e])
    nonzero.update({alpha: 0, e: 0})
    contains(equations(chart, nonzero, (0, 1)), [f])
    nonzero[f] = 0
    contains(equations(chart, nonzero, (1,)), [b])
    nonzero.update({b: 0, A: 0})
    T, S, I = symbols("a0300 a2300 a2301")
    contains(equations(chart, nonzero, range(10)), [
        P, Q+g, R, N-beta*g, K-c*g, J-d*g, I-s*g, S-g*T,
    ])


def check_delta_with_zero_first_pivot():
    chart=graph((0,2,5,6))
    T,S=symbols("a0300 a1300")
    fixed={a:0,delta:1}
    contains(equations(chart,{**fixed,alpha:1},(1,)),[c,g,d+e])
    contains(equations(chart,{**fixed,alpha:1,c:0,g:0,d:-e},range(10)),[s+b*e,T+A*e,h+e*e,H+e*P,S+e*Q,M+e*f])
    contains(equations(chart,{**fixed,alpha:0},(1,)),[c,d])
    contains(equations(chart,{**fixed,alpha:0,c:0,d:0},range(10)),[s+b*e,T+A*e])
    z={**fixed,alpha:0,c:0,d:0,e:0,s:0,T:0}
    contains(equations(chart,{**z,b:1},range(10)),[g,h])
    contains(equations(chart,{**z,b:0,A:1},range(10)),[g,h])
    wide=graph((0,4,6,9))
    contains(equations(wide,{**fixed,epsilon:1},(1,)),[b,c,d])
    contains(equations(wide,{**fixed,epsilon:1,b:0,c:0,d:0},range(10)),[A,s,T])


def check_delta_with_nonzero_first_pivot():
    chart = graph((0, 4, 6, 9))
    fixed = {a: 1, delta: 1}
    contains(equations(chart, fixed, (1,)), [c, d, b*epsilon])
    T, S, I = symbols("a0300 a2300 a2301")
    fixed.update({b: 0, c: 0, d: 0, A: 0, T: 0, s: 0})
    contains(equations(chart, fixed, range(10)), [f, g, R, N, K, J, S, I])


def check_alpha_beta_with_nonzero_first_pivot():
    wide = graph((0, 1, 3, 8))
    fixed = {a: 1, gamma: 0, delta: 0}
    contains(equations(wide, fixed, (0, 1)), [
        alpha*(e-2), alpha*epsilon, beta*e-b*epsilon,
    ])
    contains(equations(wide, {**fixed, alpha: 0}, (1,)), [beta*f])

    chart = graph((0, 1, 3, 4))
    alpha_chart = {a: 1, alpha: 1, e: 2}
    contains(equations(chart, alpha_chart, range(3)), [c, g, b+2*f, h-2*d])
    alpha_chart.update({c: 0, g: 0, b: 0, f: 0, d: 0, h: 0, A: 0})
    T, S, I, L, O = symbols("a0300 a2300 a2301 a1300 a2311")
    contains(equations(chart, alpha_chart, range(10)), [
        P, s, H, M, I, R, N, 2*T+K, 2*S-Q*K, L-O,
    ])

    chart = graph((0, 1, 2, 4))
    beta_chart = {a: 1, beta: 1, b: 0, e: 0, f: 0, A: 0}
    contains(equations(chart, beta_chart, range(10)), [
        P, Q+N, g, R, K-N*c, O-N*d, I-N*s, S-N*T,
    ])


def check_alpha_with_zero_first_pivot():
    chart=graph((0,1,3,8))
    T,S=symbols("a0300 a1300")
    fixed={a:0,delta:0,alpha:1,gamma:0,epsilon:0,e:0,b:0,d:0}
    single={**fixed,beta:0}
    contains(equations(chart,single,range(10)),[c+2*g,h+2*f*g,M,H-f*s,S-f*T-P*s,P*g,Q*g+R*h/4,2*A+P-R])
    mixed={**fixed,beta:1,s:0,P:0}
    contains(equations(chart,mixed,range(10)),[Q-f*A,h-f*c,H,M,S-f*T,c+f+2*g])


def check_beta_with_zero_first_pivot():
    chart = graph((0, 1, 3, 8))
    fixed = {a: 0, alpha: 0, beta: 1, gamma: 0, delta: 0, e: 0, f: 0, c: 0, d: 0, s: 0}
    T, L, inverse = symbols("a0300 a1300 inverse")
    zero = {**fixed, b: 0}
    contains(equations(chart, zero, range(10)), [2*A-R, P, Q+R*g])
    zero.update({A: 1, R: 2})
    contains(equations(chart, zero, range(10)), [
        h, epsilon, P, Q+2*g, H, M, N, L-K*g, 2*T+K,
    ])

    nonzero = {**fixed, b: 1, epsilon: 0}
    contains(equations(chart, {**nonzero, h: 0}, range(10)), [
        2*A-R-2*g, P+2*g, Q+2*g*A, H, M, N, L-K*g, 2*T+K,
    ])
    contains(equations(chart, nonzero, range(10)) + [inverse*h-1], [
        A, P+2*g, Q-h, R+2*g, H, K, M, N, T, L,
    ])


def check_arithmetic_rank_three_first_pivot():
    x, y, z, w = VARIABLES
    commutators = [x*x, 0, 0, x*z, x*w+h*x*z, 0]
    center = central_matrix(coefficient_matrix(commutators))
    assert pivot_minor(center, {h: 1}) == 32*h
    assert [v.subs(h, 0) if hasattr(v, "subs") else v for v in commutators] == (
        brackets(x*z, x*w)
    )
    nonzero_second_pivot = [x*x, x*y, 0, 2*x*z-y*y/2, 0, 0]
    center = central_matrix(coefficient_matrix(nonzero_second_pivot))
    assert center.nullspace() == [Matrix([0]*9+[1])]


def check_arithmetic_rank_three_second_pivot():
    chart = graph((0, 1, 2, 3))
    T, L = symbols("a0300 a1300")
    fixed = {a: 0, b: 1, c: 0, e: 0, g: 0, s: 0, P: 0}
    contains(equations(chart, {**fixed, f: -1, d: 0}, range(10)), [
        T+K, H-K, L+A*K, M, N, h,
    ])
    contains(equations(chart, {**fixed, f: 0, d: 0}, range(10)), [Q*T])


if __name__ == "__main__":
    check_overlaps()
    check_centers()
    check_third_pivot()
    check_two_zero_commutators()
    check_epsilon_only()
    check_epsilon_with_nonzero_first_pivot()
    check_gamma_exclusion()
    check_delta_with_zero_first_pivot()
    check_delta_with_nonzero_first_pivot()
    check_alpha_beta_with_nonzero_first_pivot()
    check_alpha_with_zero_first_pivot()
    check_beta_with_zero_first_pivot()
    check_arithmetic_rank_three_first_pivot()
    check_arithmetic_rank_three_second_pivot()
    print("Rank-four arithmetic reductions verified.")
