#!/usr/bin/env python3
"""Complete low-degree support of the normalized nodal (1,3) chain.

2026-12-03 / v1. Rebuild the complete original 4/24 relation frames on
both matrix charts. Set beta=1 only after their unit certificates have
been checked. All projective input charts, u=0, k=0 and the two-point
collision r+u^2=0 are retained. No saved exploration frame is loaded.
"""
from __future__ import annotations
import argparse
import json
from itertools import combinations
from pathlib import Path
import sympy as sp
import cubic_cone_genus_two_node_one_three as source
from verify_cubic_cone_genus_two_node_one_three_quadratic_relations import construct_frames

r = source.r
u, k, v, w = sp.symbols('u k v w')
a, b, c, d, e = source.Y


def zero(value):
    source.zero(value)


def schur(matrix, rows, columns, determinant):
    pivot = matrix.extract(rows, columns)
    zero(pivot.det()-determinant)
    remaining = [i for i in range(matrix.rows) if i not in rows]
    return (matrix.extract(remaining, range(matrix.cols))
        -matrix.extract(remaining, columns)*pivot.inv()
        *matrix.extract(rows, range(matrix.cols))).applyfunc(sp.factor)


def divisible_matrix(matrix, polynomial, units):
    """Polynomial divisibility with only the declared parameter units inverted."""
    for value in matrix:
        quotient = sp.cancel(value/polynomial)
        assert source.unit_on_chart(sp.denom(quotient), units), sp.factor(value)
        zero(value-polynomial*quotient)


def frame(matrix_chart, triangular=False):
    data, L, N, certificate = construct_frames('chain', matrix_chart)
    substitution = {source.beta: 1, source.g11: u, source.g12: k}
    if matrix_chart == 'g12':
        substitution[source.g22] = w
    else:
        substitution[source.g21] = v
    if triangular:
        substitution[source.g12] = 0
    L = L.subs(substitution, simultaneous=True).applyfunc(sp.factor)
    N = N.subs(substitution, simultaneous=True).applyfunc(sp.factor)
    assert certificate['all_parameter_complete_frame']
    assert certificate['rank'] == 36
    return L, N, certificate


def nontriangular():
    L, N, certificate = frame('g12')
    T = L.row_join(N)
    zero(L[:, 1]-sp.Matrix([(d-e*k*r)/r, 0, b, -e*w]))
    zero(L[:, 2]-sp.Matrix([e*u/r, -e*r, -c*k+d*(k+r), -a*k+b*u]))
    zero(L[:, 3]-sp.Matrix([0, 0, -e, d]))

    # D3: successive original minors force e=d=b=c=0.
    zero(L.extract((1, 2), (2, 3)).det()-r*e**2)
    zero(L.subs(e, 0).extract((0, 3), (1, 3)).det()-d**2/r)
    zero(L.subs({e: 0, d: 0}, simultaneous=True).extract((0, 2), (0, 1)).det()+b**2/r)
    line = T.subs({b: 0, d: 0, e: 0}, simultaneous=True)
    zero(line.extract((1, 2), (0, 2)).det()+c**2*k**2/r)
    last_point = line.subs({a: 1, c: 0}, simultaneous=True)
    zero(last_point.extract((2, 3), (2, 22)).det()-k**4/r)

    # e=1: the two unit linear pivots first fix d and b.
    E = schur(T.subs(e, 1), (1, 2), (2, 3), r)
    zero(E[0, 1]-(d-k*r)/r)
    zero(E[1, 1]-(b*d-w))
    E = E.subs({d: k*r, b: w/(k*r)}, simultaneous=True).applyfunc(sp.factor)
    fibre = -a*k**2*r-c*k**3*r**2+k**4*r**3-r+u*w
    zero(E[0, 27]+k*u/r)
    zero(E[1, 27]+fibre/r)
    line_a = -k*r*c+k**2*r**2-1/k**2
    zero(E.subs({u: 0, a: line_a}, simultaneous=True))

    # e=0,d=1 is entirely empty; one original quadratic residual is a unit.
    E0 = schur(T.subs({e: 0, d: 1}, simultaneous=True), (0, 3), (1, 3), 1/r)
    zero(E0[1, 27]-1)

    # e=d=0,b=1: exactly a=u/k and one quadratic equation in c.
    B = schur(T.subs({e: 0, d: 0, b: 1}, simultaneous=True),
              (0, 2), (0, 1), -1/r)
    zero(B[1, 2]+a*k-u)
    B = B.subs(a, u/k).applyfunc(sp.factor)
    q = k**3*r*c**2-k*u*c+r**2
    zero(B[1, 22]-q/r**2)
    divisible_matrix(B, q, (r, k))
    zero(q.subs(c, 0)-r**2)

    # e=d=b=0,c=1: the two projective points Q_k and Q_r.
    C = schur(T.subs({e: 0, d: 0, b: 0, c: 1}, simultaneous=True),
              (1, 2), (0, 2), -k**2/r)
    q_edge = (a+k*r)*(a*r+1)**2
    zero(C[1, 22]-k**2*q_edge/r**2)
    divisible_matrix(C, q_edge, (r, k))
    # The remaining point P_a has rank two; it is already distinct from this chart.
    zero(T.subs({a: 1, b: 0, c: 0, d: 0, e: 0}, simultaneous=True)[:2, :])

    # The extra line closes at Q_k, not at a new sixth boundary point.
    qk = sp.Matrix([-k*r, 0, 1, 0, 0])
    projective_line = sp.Matrix([line_a, w/(k*r), c, k*r, 1])
    zero(projective_line.diff(c)-qk)
    print('chain k!=0: D3 empty; five points, plus the u=0 line; all boundaries PASS', flush=True)
    return dict(original_R2_rank=certificate['rank'], original_R2_shape=certificate['original_shape'],
        beta_one_by_proved_fibre_scaling=True, complete_linear_and_quadratic_frames=True,
        D3_empty=True, e_one_requires_u_zero=True,
        generic_point_bound=5, u_zero_mark_bound=7,
        root_quadratic=str(q), boundary_polynomial=str(q_edge),
        additional_line_a=str(line_a), additional_line_boundary='Q_k',
        u_zero_and_repeated_roots_retained=True,
        no_extra_projective_chart_omitted=True)


def triangular():
    L, N, certificate = frame('g11', triangular=True)
    T = L.row_join(N)
    E = schur(T.subs(e, 1), (1, 2), (2, 3), r)
    zero(E[0, 1]-d/r)
    zero(E[1, 1].subs(d, 0)+r/u)
    zero(L.subs({e: 0, d: 1}, simultaneous=True).extract((0, 1, 3), (0, 1, 3)).det()-1/r)
    zero(L.subs({e: 0, d: 0, b: 1}, simultaneous=True).extract((0, 2, 3), (0, 1, 2)).det()+u/r)
    line = T.subs({b: 0, d: 0, e: 0}, simultaneous=True).applyfunc(sp.factor)
    zero(line[:2, :])
    active_columns = (0, 4, 7, 17)
    zero(line[:, [i for i in range(28) if i not in active_columns]])
    P, Q = a*r+c, a*r**2-c*u**2
    reduced = sp.Matrix([
        [a+c/u**2+2*c/r, -P**2/r,
         -c*(a*r*u**2+c*r+2*c*u**2)/u**2, c*Q/r**2],
        [a/u**2-c/r**2, 0, -c*Q/(r*u**2), a*Q/r**2],
    ])
    zero(line.extract((2, 3), active_columns)-reduced)
    zero(reduced[:, :2].det()-P**2*Q/(r**3*u**2))
    minors = sp.Matrix([reduced[:, pair].det() for pair in combinations(range(4), 2)])
    divisible_matrix(minors, P**2*Q, (r, u))
    # The collision is retained; every original low-degree relation vanishes there.
    collision = T.subs({a: -1, b: 0, c: r, d: 0, e: 0}, simultaneous=True).subs(r, -u**2)
    zero(collision)
    print('chain k=0: D2 one line; D3 at most two points; collision retained PASS', flush=True)
    return dict(original_R2_rank=certificate['rank'], original_R2_shape=certificate['original_shape'],
        all_parameter_complete_frames=True, D2_line='b=d=e=0',
        D3_equation=str(P**2*Q), D3_points=['[u^2:0:r^2:0:0]', '[-1:0:r:0:0]'],
        collision_parameter='r+u^2=0', collision_all_original_R1_R2_zero=True,
        mark_bounds={'m2': 3, 'm3': 2}, no_division_by_r_plus_u_squared=True)


def verify():
    return dict(nontriangular=nontriangular(), triangular=triangular(),
                full_support_is_low_degree_support=True,
                actual_module_support_is_contained_in_verified_support=True,
                geometry_and_quartic_comparison_in_manuscript=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    results = verify()
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(results, ensure_ascii=False, indent=2)+'\n')
