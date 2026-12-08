"""Reduce rank-five non-arithmetic charts with nonzero first commutator pivots."""

from sympy import groebner, symbols, sympify

from verify_central_pbw_commutative_arithmetic_weights import overlap_equations
from verify_central_pbw_commutative_rank_six_all_weights import (
    a, b, c, d, e, f, g, h, s, alpha, beta, gamma, delta, epsilon,
    TRACE, contains, equations, graph,
)


U, P, H, K, M, N = symbols("a0200 a1201 a1301 a2302 a1311 a2312")


def weighted_equations(coefficients, assumptions, losses, weights):
    substituted = {
        key: value.subs(TRACE, simultaneous=True).subs(assumptions, simultaneous=True)
        for key, value in coefficients.items()
    }
    grouped = overlap_equations(substituted, weights)
    return [equation for loss in losses for equation in grouped[loss]]


def check_double_left():
    weights = (0, 2, 5, 6)
    coefficients = graph(weights)
    normalized = {a: 1, alpha: 1, delta: 1, c: 0, g: 0, d: 2-e}
    contains(equations(coefficients, normalized, (2,)), [s+2*f+b*e-b, h+e**2-2*e])
    normalized.update({s: -2*f-b*e+b, h: 2*e-e**2})
    contains(weighted_equations(coefficients, normalized, (5, 6), weights),
             [b+2*f, M-f*(2-e), N])
    normalized.update({b: -2*f, s: 2*f*(e-2),
                       symbols("a1311"): f*(2-e), symbols("a2312"): 0})
    contains(weighted_equations(coefficients, normalized, (6,7), weights), [H-(2-e)*P])


def check_alpha_only():
    weights = (0, 1, 3, 4)
    coefficients = graph(weights)
    normalized = {a:1, alpha:1, e:2, g:-c/2}
    contains(equations(coefficients, normalized, (2,)), [b+2*f, c, h-2*d])
    normalized.update({c:0, g:0, b:0, f:0, d:0, h:0, U:0})
    contains(equations(coefficients, normalized, (2,3)), [
        P, H, M, N, s, symbols("a2303"),
    ])


def check_delta_only():
    coefficients = graph((0,2,5,6))
    normalized = {
        a:1, b:1, delta:1, alpha:0, c:0, d:0, s:0,
        U:0, symbols("a0300"):0,
    }
    contains(equations(coefficients, normalized, (2,)), [e+2*f-1, g])
    normalized.update({e:1-2*f, g:0})
    contains(equations(coefficients, normalized, (3,)), [
        P, symbols("a2303"), h, M, N,
    ])
    normalized.update({P:0, symbols("a2303"):0, h:0, M:0, N:0})
    contains(equations(coefficients, normalized, (4,)), [H, K, symbols("a2311")])

    coefficients = graph((0,4,6,9))
    vanishing_second_pivot = {
        a:1, b:0, delta:1, c:0, d:0, s:1, U:0, symbols("a0300"):0,
    }
    contains(equations(coefficients, vanishing_second_pivot, (2,3)), [sympify(1)])


def check_gamma_and_beta():
    extreme = graph((0, 1, 2, 5))
    contains(equations(extreme, {a:1, gamma:1, e:0, f:0}, (1,)), [b])
    near = graph((0, 1, 2, 4))
    normalized = {a:1, b:1, beta:1, f:0, epsilon:e}
    contains(equations(near, normalized, (2,), (0,1,2,4)), [e-1])


if __name__ == "__main__":
    check_double_left()
    check_alpha_only()
    check_delta_only()
    check_gamma_and_beta()
    print("Non-arithmetic reductions with nonzero first two pivots verified.")
