#!/usr/bin/env python3
"""Complete support cover for finite cuspidal triangular joints with m!=0.

2026-12-03 / v1.  Rebuilds original polynomial relations. Only selected
necessary relations are used; no uniform specialization of the generic
quadratic frame is assumed. All denominators are units in m,tau,tau-1.
The exceptional F-identically-zero quartic bound is certified separately.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import sympy as s

import cubic_cone_genus_two_cusp_finite_nonscalar as source
from cubic_cone_genus_two_flint_kernel import polynomial_kernel_flint
from verify_cubic_cone_genus_two_finite_triangular_linear_frames import construct_frame

tau, u, m, v, n = source.tau, source.u, source.m, source.v, source.n
a, b, c, d, e = source.Y
A, X, Z, Y, zeta = s.symbols('A X Z Y zeta')
delta = tau-1
gap = 2*tau*u-tau+1
g = 2*tau*u+1
tp = tau*u+tau+1
h = tau*u-tau+1
M = 2*m*u/(delta*tau)
N = (m*tau**3*v-n*delta)/(tau**4*delta)
P = -Z**2+M*Z+N
F = (u-3)*P+2*Z*(gap*Z+tau*v)/tau
J = v**2/tau-gap**2*(M*Z+N)/tau**3
d0 = -g*tp/tau**3
c0 = v*tp/tau**2


def eq(left, right=0):
    value = s.cancel(left-right)
    assert value == 0, s.factor(value)


def matrix_eq(left, right):
    assert left.shape == right.shape
    for x, y in zip(left, right):
        eq(x, y)


def schur(pivot, matrix, rows):
    """Return the full residual; the chosen two rows become zero."""
    return (matrix-pivot*pivot.extract(rows, [0, 1]).inv()
            *matrix.extract(rows, range(matrix.cols))).applyfunc(s.cancel)


def original_frames():
    _, data, _, _, cert, linear = construct_frame('cusp', 'm_nonzero')
    linear = (linear*s.diag(*[1/q for q in cert['free_coordinates']])).applyfunc(s.cancel)
    _, _, _, _, _, quadratic = construct_frame('cusp', 'm_nonzero', 2)
    return data, linear, quadratic


def verify_affine(linear, quadratic):
    first = {a:A+tau*b+n/tau**4, d:d0+X, e:1}
    initial = linear.subs(first, simultaneous=True).applyfunc(s.cancel)
    pivot = initial[:, [1, 3]]
    matrix_eq(pivot.extract([0, 1], [0, 1]), s.diag(1, 1/tau))
    residual = schur(pivot, initial, [0, 1])
    cs = c0+delta*tau**2*A*X/m
    eq(residual[2, 2], c-cs)
    first[c] = cs
    reduced_linear = linear.subs(first, simultaneous=True).applyfunc(s.cancel)
    pivot = reduced_linear[:, [1, 3]]
    chosen = {}
    for j in (20, 21, 23):
        chosen[j] = schur(pivot, quadratic[:, j].subs(first, simultaneous=True), [0, 1])
    B = delta*tau*(g*A+tau*b)+m*v
    eq(chosen[23][2]-tau*delta*chosen[20][2], 2*m**2*tau**3*B)
    # This unit identity forces B=0 also when X=0, u=0, or w=0.
    change = {A:m*Z/(delta*tau**2), b:-m*(g*Z+tau*v)/(delta*tau**3)}
    eq(B.subs(change, simultaneous=True))
    coordinates = {
        a:n/tau**4-m*(2*u*Z+v)/(delta*tau),
        b:-m*(g*Z+tau*v)/(delta*tau**3),
        c:c0+Z*X, d:d0+X, e:1,
    }
    affine = reduced_linear.subs(change, simultaneous=True).applyfunc(s.cancel)
    matrix_eq(affine, linear.subs(coordinates, simultaneous=True))
    residual = schur(affine[:, [1, 3]], affine, [0, 1])
    E = X*P+J
    eq(residual[2, 0], E)
    eq(residual[3, 0], tp*E/tau+X*F)
    chosen = {j:q.subs(change, simultaneous=True).applyfunc(s.cancel)
              for j, q in chosen.items()}
    eq(chosen[20][2], m**2*tau**5*E+m**2*tau**3*tp*F)
    eq(chosen[21][2]-(m**2-n*delta**2)*chosen[20][2], -2*m**4*tau**4*F)
    eq(J, (tau**2*v**2-gap**2*(Z**2+P))/tau**3)
    eq(s.Poly(P, Z).LC(), -1)
    return coordinates


def verify_boundary(linear, quadratic):
    # e=0,d=1: the indicated original quadratic forces a=b=0.
    boundary = linear.subs({e:0, d:1})
    pivot = boundary[:, [2, 3]]
    eq(pivot.extract([0, 2], [0, 1]).det(), 1)
    residual = schur(pivot, boundary, [0, 2])
    eq(residual[1, 0], -a*(u-1)+b*h)
    parameter = {a:h*Y, b:(u-1)*Y}
    eq(parameter[a]-tau*parameter[b], Y)
    boundary = boundary.subs(parameter, simultaneous=True)
    pivot = boundary[:, [2, 3]]
    q = quadratic[:, 1].subs({e:0, d:1}).subs(parameter, simultaneous=True)
    eq(schur(pivot, q, [0, 2])[1], -Y**2*tau**5*delta)
    point = {a:0, b:0, e:0, d:1}
    boundary = linear.subs(point)
    pivot = boundary[:, [2, 3]]
    eq(schur(pivot, boundary, [0, 2])[3, 0],
       (F+(2+1/tau)*P).subs(Z, c))
    q = quadratic[:, 22].subs(point)
    eq(schur(pivot, q, [0, 2])[3], m**4*tau**8*delta*P.subs(Z, c))

    # e=d=0,c=1: a constant column operation produces a unit pivot.
    boundary = linear.subs({e:0, d:0, c:1})
    extra = (boundary[:, 2]-d0*boundary[:, 1]).applyfunc(s.cancel)
    matrix_eq(extra, s.Matrix([0, 0, 1, -g/tau]))
    pivot = boundary[:, 0].row_join(extra)
    eq(pivot.extract([0, 2], [0, 1]).det(), 1)
    eq(schur(pivot, boundary[:, 1], [0, 2])[3],
       tau*delta*(g*a-2*tau**2*u*b)/m)
    parameter = {a:2*tau**2*u*Y, b:g*Y}
    eq(parameter[b]-parameter[a]/tau, Y)
    pivot = pivot.subs(parameter, simultaneous=True)
    q = quadratic[:, 1].subs({e:0, d:0, c:1}).subs(parameter, simultaneous=True)
    eq(schur(pivot, q, [0, 2])[1], -Y**2*tau**7*delta)
    q = quadratic[:, 22].subs({e:0, d:0, c:1}).subs(parameter, simultaneous=True)
    eq(schur(pivot, q, [0, 2])[3].subs(Y, 0), -m**4*tau**8*delta)

    # The final projective line, including b=0, contributes at most three points.
    boundary = linear.subs({c:0, d:0, e:0})
    q = quadratic[:, 20].subs({c:0, d:0, e:0})
    determinant = boundary[:, [0, 1]].row_join(q).extract([1, 2, 3], [0, 1, 2]).det()
    eq(determinant, -tau**8*delta**3*a*(a-delta*b)**2
       *(tp*a-tau*(tp+1)*b)/m)
    eq((tp+1)-tp, 1)
    return dict(d_chart='a=b=0, P(c)=F(c)=0', c_chart='empty',
        final_line='a*(a-(tau-1)*b)^2*((tau*u+tau+1)*a-tau*(tau*u+tau+2)*b)=0')


def verify_fibre_and_exceptional_identities(coordinates):
    line = {v:-gap*zeta/tau, n:m*tau**2*zeta-tau**4*zeta**2}
    eq(P.subs(Z, zeta).subs(line, simultaneous=True))
    eq((gap*Z+tau*v).subs(Z, zeta).subs(line, simultaneous=True))
    eq(J.subs(Z, zeta).subs(line, simultaneous=True))
    eq(F.subs(Z, zeta).subs(line, simultaneous=True))
    eq(s.Poly(F, Z).coeff_monomial(Z**2), 3*u+1+2/tau)
    eq(s.Poly(F, Z).coeff_monomial(Z), 2*v+M*(u-3))
    eq(F.subs(Z, 0), (u-3)*N)
    u0 = -(tau+2)/(3*tau)
    v0 = -m*u0*(u0-3)/(delta*tau)
    first = {u:u0, v:v0, n:m*tau**3*v0/delta}
    second = {tau:-s.Rational(1, 5), u:3, v:0}
    eq(F.subs(first, simultaneous=True))
    eq(F.subs(second, simultaneous=True))
    # All exceptional boundary candidates are in the rational curve closure
    # or its root lines, except the two fixed points Q0 and Qdelta.
    eq(tp*2*tau**2*u-tau*(tp+1)*g, -tau*(3*tau*u+tau+2))
    eq(g-2*tau*u, 1)
    curve = [s.cancel(coordinates[a]*P), s.cancel(coordinates[b]*P),
             c0*P-Z*J, d0*P-J, P]
    assert all(s.Poly(f, Z).degree() <= 3 for f in curve)
    eq(s.Poly(curve[0], Z).coeff_monomial(Z**3), 2*m*u/(delta*tau))
    eq(s.Poly(curve[1], Z).coeff_monomial(Z**3), m*g/(delta*tau**3))
    return dict(line_family={str(k):str(z) for k, z in line.items()},
        exceptional_families=[{str(k):str(z) for k, z in first.items()},
                              {str(k):str(z) for k, z in second.items()}],
        exceptional_curve_degree_plus_root_lines_at_most=3,
        exceptional_designated_marks_at_most=12)


def verify_line_quartics():
    families = [
        ('one_line', {v:-gap*zeta/tau, n:m*tau**2*zeta-tau**4*zeta**2}, 63),
        ('two_lines', {u:delta/(2*tau), v:0}, 61),
    ]
    answer = []
    for name, substitution, rank in families:
        data = source.model('triangular')
        data['inputs'] = [s.factor(f.subs(substitution, simultaneous=True))
                          for f in data['inputs']]
        data['parameters'] = tuple(sorted(
            set().union(*(f.free_symbols for f in data['inputs']))
            - set(data['source_variables']), key=s.default_sort_key))
        operator, _, _, _ = source.relation_operator(data, 4, with_kernel=False)
        cert = {}
        kernel, _ = polynomial_kernel_flint(operator, data['parameters'],
            certificate=cert, native=True)
        assert cert['rank'] == rank and len(kernel) == 70-rank
        assert cert['original_operator_kernel_verified']
        answer.append(dict(family=name, generic_rank=rank,
                           uniform_quartic_dimension_lower_bound=70-rank))
        print('PASS cusp triangular', name, ': original I4 lower bound', 70-rank, flush=True)
    return answer


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    _, linear, quadratic = original_frames()
    coordinates = verify_affine(linear, quadratic)
    print('PASS cusp triangular m!=0: affine support satisfies F(Z)=X*P(Z)+J(Z)=0.', flush=True)
    boundary = verify_boundary(linear, quadratic)
    print('PASS cusp triangular m!=0: all projective boundary charts.', flush=True)
    identities = verify_fibre_and_exceptional_identities(coordinates)
    quartics = verify_line_quartics()
    print('PASS cusp triangular m!=0: line families and exceptional curve closure identities.', flush=True)
    if args.json:
        args.json.write_text(json.dumps(dict(date='2026-12-03', version=1,
            scope='finite cusp g12=0, r=1, m*tau*(tau-1)!=0',
            relation_frame_specialization_assumed=False,
            P=str(P), F=str(s.factor(F)), J=str(J),
            affine_coordinates={str(k):str(z) for k, z in coordinates.items()},
            boundary=boundary, identities=identities, line_quartics=quartics,
            exceptional_quartic_bound_source=
              'verify_cubic_cone_genus_two_cusp_triangular_asymmetric_exception.py'),
            ensure_ascii=False, indent=2)+'\n')


if __name__ == '__main__':
    main()
