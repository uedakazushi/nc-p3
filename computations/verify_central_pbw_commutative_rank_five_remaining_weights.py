"""Check reductions in the non-arithmetic rank-five charts."""

from sympy import Matrix, Rational, cancel, expand, hessian, linsolve, symbols

from verify_central_pbw_commutative_rank_five_arithmetic import central_matrix, pivot_minor
from verify_central_pbw_commutative_rank_five_arithmetic_complete import coefficient_matrix
from verify_central_pbw_commutative_rank_six_all_weights import (
    a, b, c, d, e, f, g, h, s, alpha, beta, gamma, delta, epsilon,
    contains, equations, graph,
)
from verify_central_pbw_commutative_jacobian_limits import VARIABLES, brackets
from verify_central_pbw_commutative_rank_six_limit import transform


A, P, Q, R, H, K, M, N, J = symbols("a0200 a1201 a1200 a2303 a1301 a2302 a1311 a2312 a2311")


def check_right():
    extreme = graph((0,1,2,5))
    contains(equations(extreme,{a:1,gamma:1,e:0,f:0},(1,)), [b])
    contains(equations(extreme,{a:1,gamma:1,b:0,e:0,f:0},(1,)), [P])
    near = graph((0,1,2,4))
    contains(equations(near,{a:1,b:0,beta:1,A:0,e:0,f:0},(2,)), [P])

    chart = graph((0,2,3,5))
    normalized = {a:1,b:0,epsilon:1,A:0}
    contains(equations(chart,normalized,(2,)), [f,g+c*e,d*e,R-P])
    normalized.update({f:0,g:-c*e})
    contains(equations(chart,normalized,(2,3)), [P,R])
    normalized.update({P:0,R:0,d:0,s:1,Q:0,symbols("a0300"):0})
    contains(equations(chart,normalized,(3,)), [2*M-e+1,N+e])
    normalized.update({M:(e-1)/2,N:-e})
    contains(equations(chart,normalized,(4,5,6)), [
        H,K,J,symbols("a2301"),symbols("a2300"),
    ])

    x,y,z,w = VARIABLES
    commutators = [
        x*x,0,c*x*z+x*y,e*x*z,
        (2-e)*x*w+c*(2*e-1)*y*z+z*z+(e-1)*y*y/2+h*x*z,
        -c*e*z*z-e*y*z,
    ]
    center = central_matrix(coefficient_matrix(commutators))
    assert pivot_minor(center,{c:0,e:2,h:0}) == expand(2*e*(e-1)**2*(3*e-5))
    assert pivot_minor(center.subs(e,Rational(5,3)),{c:0,h:0}) == Rational(160,27)
    assert pivot_minor(center.subs(e,1),{c:0,h:1}) == -8*h
    commutators = [value.subs({e:1,h:0}) if hasattr(value,"subs") else value
                   for value in commutators]
    change = Matrix([[1,0,0,0],[0,1,-c,0],[0,0,1,0],[0,0,0,1]])
    target = [x*x,0,x*y,x*z,x*w+(1-c*c)*z*z,-y*z]
    assert all(expand(v-u)==0 for v,u in zip(transform(commutators,change),target))


def check_left_zero():
    chart = graph((0,2,5,6))
    first = {a:0,alpha:1,delta:1,c:0,g:0,d:-e}
    contains(equations(chart,first,(2,3)), [s+b*e,symbols("a0300")+A*e])
    second = {a:0,alpha:0,delta:1,c:0,d:0}
    contains(equations(chart,second,(2,3)), [s+b*e,symbols("a0300")+A*e])
    wide = graph((0,4,6,9))
    contains(equations(wide,{a:0,b:0,delta:1,epsilon:1,c:0,d:0},(2,)), [A,s])


def check_zero_first_pivot():
    chart = graph((0, 1, 3, 8))
    normalized = {a: 0, delta: 0, gamma: 1}
    contains(equations(chart, normalized, (0, 1)), [e])
    mixed = {**normalized, e: 0, alpha: 1}
    contains(equations(chart, mixed, range(5)), [P - b*f, Q - A*f])
    normalized.update({e: 0, alpha: 0})
    contains(equations(chart, normalized, (0, 1)), [f])
    normalized[f] = 0
    contains(equations(chart, normalized, range(3)), [
        P - b*epsilon, Q - A*epsilon,
    ])

    normalized = {a: 0, delta: 0, alpha: 0, gamma: 0, beta: 1}
    contains(equations(chart, normalized, range(3)), [e**2, f, b*epsilon-e])
    normalized.update({e: 0, f: 0})
    contains(equations(chart, normalized, range(4)), [
        P + b*(c+2*g), Q + A*(c+2*g) - b*(c*(c+2*g)+h),
    ])


def check_beta_normal_form():
    chart = graph((0, 1, 3, 8))
    inverse = symbols("inverse")
    normalized = {
        a: 0, delta: 0, alpha: 0, beta: 1, gamma: 0, epsilon: 0,
        b: 1, e: 0, f: 0, c: 0, d: 0, s: 0,
    }
    contains(equations(chart, normalized, range(10)) + [inverse*h-1], [
        A, P+2*g, Q-h, R+2*g, H, K, M, N,
        symbols("a0300"), symbols("a1300"),
    ])

    x, y, z, w = VARIABLES
    U, V, W = symbols("U V W")
    commutators = [
        0, x*y, y*z, h*x*x-2*g*x*y, h*x*z-2*g*y*z,
        g*z*z-2*g*x*w+y*w+U*x*x+V*x*y+W*y*y,
    ]
    center = central_matrix(coefficient_matrix(commutators))
    coordinates = Matrix(symbols("p:10"))
    equations_for_center = center*coordinates
    free_y_square, free_z_square = coordinates[4], coordinates[7]
    rows = [12, 6, 11, 5, 1, 4, 30, 31]
    (solution,) = linsolve([equations_for_center[row] for row in rows], list(coordinates))
    residual = center*Matrix(solution)
    assert expand(residual[65]) == -2*g*free_z_square
    assert expand(residual[34].subs(free_z_square, 0)) == 4*g*free_y_square
    expected = 2*(U-W*h)*free_z_square/h
    assert set(cancel(value.subs(g, 0)) for value in residual) == {
        0, cancel(expected), cancel(-h*expected),
    }

    commutators = [0, x*y, y*z, h*x*x, h*x*z, y*w+W*h*x*x+V*x*y+W*y*y]
    change = Matrix.eye(4)
    change[3, 0], change[3, 1] = -V/2, -W
    assert transform(commutators, change) == [
        value/4 for value in brackets(y*y-h*x*x, z*z-2*x*w)
    ]
    u, v = symbols("u v")
    first = y*y-h*x*x
    second = z*z-2*x*w+h*x*x/4
    assert expand(hessian(u*first+v*second, VARIABLES).det()) == -16*u*v**3


if __name__ == "__main__":
    check_right()
    check_left_zero()
    check_zero_first_pivot()
    check_beta_normal_form()
    print("Verified rank-five reductions for non-arithmetic weights.")
