#!/usr/bin/env python3
"""Uniform original R1 frames for finite lower triangular node/cusp joints.

2026-12-03 / v1.  The three strata m!=0, m=0 v!=0, m=v=0 cover
all finite residual quadratics, including repeated and zero roots.
Every frame and maximal minor is rebuilt from the original five sections.
This proves dim R1=4 and det L not identically zero in every fibre;
it is not an exclusion of these geometric models from actual windows.
"""
from __future__ import annotations

import argparse
import importlib
import json
from pathlib import Path

import sympy as s

from cubic_cone_genus_two_flint_kernel import polynomial_kernel_flint


STRATA = ('m_nonzero', 'm_zero_v_nonzero', 'm_v_zero')


def construct_frame(kind, stratum, degree=1):
    source = importlib.import_module(
        'cubic_cone_genus_two_' + kind + '_finite_nonscalar')
    assert stratum in STRATA
    data = source.model('triangular')
    substitution = ({} if stratum == 'm_nonzero' else
        {source.m: 0} if stratum == 'm_zero_v_nonzero' else
        {source.m: 0, source.v: 0})
    data['inputs'] = [s.factor(f.subs(substitution)) for f in data['inputs']]
    data['parameters'] = tuple(sorted(
        set().union(*(f.free_symbols for f in data['inputs']))
        - set(data['source_variables']), key=s.default_sort_key))
    operator, powers, denominator, monomials = source.relation_operator(data, degree)
    certificate = {}
    kernel = polynomial_kernel_flint(operator, data['parameters'],
        certificate=certificate)
    values = [s.prod(data['variables'][i] for i in indices) for indices in powers]
    evaluation = s.Matrix(4, kernel.rows, lambda i, j:
        sum(kernel[j, len(powers)*i+k]*values[k] for k in range(len(powers))))
    return source, data, operator, kernel, certificate, evaluation


def unit(expression, allowed):
    numerator, denominator = s.fraction(s.factor(expression))
    for part in (numerator, denominator):
        if part == 0:
            return False
        for factor, _ in s.factor_list(part)[1]:
            if not any(s.cancel(factor/base).is_number for base in allowed):
                return False
    return True


def verify_linear(kind, stratum):
    source, data, operator, kernel, cert, linear = construct_frame(kind, stratum)
    tau, u, m, v = source.tau, source.u, source.m, source.v
    allowed = ((source.r, tau, source.r-tau, u) if kind == 'node'
               else (tau, tau-1))
    if stratum == 'm_nonzero':
        allowed += (m,)
    elif stratum == 'm_zero_v_nonzero':
        allowed += (v,)
    assert operator.shape == (22, 20)
    assert cert['rank'] == 16 and kernel.rows == 4
    assert all(unit(value, allowed) for value in cert['free_coordinates'])
    pairs = cert['pivot_pairs']
    minor = s.factor(operator.extract(
        [i for i, _ in pairs], [j for _, j in pairs]).det(method='domain-ge'))
    assert unit(minor, allowed)
    if kind == 'node':
        r, delta = source.r, source.r-tau
        expected_minor = {
            'm_nonzero': m**2*r**22*tau**31*u**16*delta**14,
            'm_zero_v_nonzero': r**20*tau**35*u**16*v,
            'm_v_zero': -r**20*tau**34*u**15,
        }[stratum]
        coefficient = {
            'm_nonzero': m**2*r*tau**10*u**7*delta**2,
            'm_zero_v_nonzero': r*tau**10*u**7*v,
            'm_v_zero': r*tau**8*u**5,
        }[stratum]
        expected_ad = coefficient
        expected_bd = coefficient*(r-tau*u)**2/u**2
    else:
        expected_minor = {
            'm_nonzero': m**2*tau**61*(tau-1)**14,
            'm_zero_v_nonzero': -tau**65*v,
            'm_v_zero': tau**65,
        }[stratum]
        coefficient = {
            'm_nonzero': -m**2*tau**17*(tau-1)**2,
            'm_zero_v_nonzero': tau**18*v/2,
            'm_v_zero': -tau**14,
        }[stratum]
        expected_ad = coefficient*(u-1)**2
        expected_bd = coefficient*(tau*u-tau+1)**2
        # These two factors cannot vanish simultaneously, even at u=0 or w=0.
        assert s.expand((tau*u-tau+1)-tau*(u-1)) == 1
    assert s.cancel(minor-expected_minor) == 0
    assert unit(coefficient, allowed)
    a, b, c, d, e = data['variables']
    ad = s.factor(linear.subs({b: 0, c: 0, e: 0}).det())
    bd = s.factor(linear.subs({a: 0, c: 0, e: 0}).det())
    assert s.cancel(ad-a**2*d**2*expected_ad) == 0
    assert s.cancel(bd-b**2*d**2*expected_bd) == 0
    return dict(kind=kind, stratum=stratum, rank=16,
        original_minor=str(minor), pivot_pairs=cert['pivot_pairs'],
        free_columns=cert['free_columns'],
        free_coordinates=[str(s.factor(x)) for x in cert['free_coordinates']],
        determinant_a2d2=str(s.factor(expected_ad)),
        determinant_b2d2=str(s.factor(expected_bd)),
        all_parameter_linear_frame=True,
        determinant_not_identically_zero_in_each_fibre=True)


def verify_deformation(kind):
    """Check the explicit scaling used in the proper-incidence corollary."""
    source = importlib.import_module(
        'cubic_cone_genus_two_' + kind + '_finite_nonscalar')
    aux = s.Symbol('aux')
    original = source.model('general')
    normalized = source.model('normalized')
    old_sub = {source.g12: aux, source.U: source.U/aux}
    new_sub = {source.m: aux*source.m, source.n: aux**2*source.n}
    if kind == 'node':
        ws = (source.r/source.tau+aux*source.v)/source.u
        old_sub[source.w] = ws
        new_sub[source.w] = ws
        assert s.cancel(source.u*ws-aux*source.v-source.r/source.tau) == 0
    else:
        new_sub[source.v] = aux*source.v
    old = [f.subs(old_sub, simultaneous=True) for f in original['inputs']]
    new = [f.subs(new_sub, simultaneous=True) for f in normalized['inputs']]
    for left, right, weight in zip(old, new, (aux**-2, aux**-2, aux**-1, 1, 1)):
        assert s.cancel(left-weight*right) == 0
    return dict(kind=kind, original_H5_regular_in_aux=True,
        scaling='U=aux^(-1)*Uprime',
        basis_diagonal=['aux^(-2)', 'aux^(-2)', 'aux^(-1)', '1', '1'],
        normalized_parameters='g12=1, vprime=aux*v, mprime=aux*m, nprime=aux^2*n')


def verify_no_three_generator_point_m_nonzero(kind):
    """One original quadratic suffices; no uniform R2 basis is assumed."""
    source, data, _, _, cert, original_linear = construct_frame(kind, 'm_nonzero')
    linear = (original_linear*s.diag(
        *[1/q for q in cert['free_coordinates']])).applyfunc(s.cancel)
    tau, u, m = source.tau, source.u, source.m
    a, b, c, d, e = data['variables']
    assert s.cancel(linear.extract([0, 1], [1, 3]).det()-e**2/tau) == 0
    divisor = source.r if kind == 'node' else 1
    assert s.cancel(linear.subs(e, 0).extract([0, 2], [2, 3]).det()
                    -d**2/divisor) == 0
    boundary = linear.subs({d: 0, e: 0})
    assert (boundary[0, :]-s.Matrix([[c, 0, 0, 0]])).applyfunc(s.cancel).is_zero_matrix
    if kind == 'node':
        r, delta = source.r, source.r-tau
        expected_column = s.Matrix([delta*tau*(a+tau*b)/m, -delta*tau*b/m])
        first = -a*u+b*(r-tau*u)
        point = {a: r-tau*u, b: u, c: 0, d: 0, e: 0}
        quadratic_index = 3
        expected_minor = m**2*r**4*tau**7*u*delta**2
    else:
        delta = tau-1
        expected_column = s.Matrix([delta*tau**2*(a-tau*b)/m, delta*tau**2*b/m])
        first = -a*(u-1)+b*(tau*u-tau+1)
        point = {a: tau*u-tau+1, b: u-1, c: 0, d: 0, e: 0}
        quadratic_index = 1
        expected_minor = tau**9*delta**2
    assert (boundary.extract([2, 3], [1])-expected_column).applyfunc(s.cancel).is_zero_matrix
    assert s.cancel(boundary[2, 2].subs({a: 0, b: 0})-c) == 0
    assert s.cancel(boundary[1, 0]-first) == 0
    # Rank <=1 first forces e=d=c=0. The second column is then nonzero,
    # and the first column's second entry forces this one projective point.
    _, _, _, _, _, quadratic = construct_frame(kind, 'm_nonzero', 2)
    witness = original_linear[:, 1].row_join(quadratic[:, quadratic_index])
    witness = witness.subs(point, simultaneous=True)
    value = s.factor(witness.extract([1, 2], [0, 1]).det())
    assert s.cancel(value-expected_minor) == 0
    return dict(kind=kind, stratum='m_nonzero',
        candidate_point=[str(point[y]) for y in data['variables']],
        quadratic_column=quadratic_index,
        unit_two_by_two_minor=str(value),
        source_D3_empty=True, uniform_R2_frame_assumed=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    results = []
    deformations = []
    rank_one_exclusions = []
    for kind in ('node', 'cusp'):
        for stratum in STRATA:
            results.append(verify_linear(kind, stratum))
            print('PASS', kind, stratum, ': original R1 has dimension 4; det L is nonzero.',
                  flush=True)
        deformations.append(verify_deformation(kind))
        print('PASS', kind, ': regular g12 deformation and exact generic scaling.', flush=True)
        rank_one_exclusions.append(verify_no_three_generator_point_m_nonzero(kind))
        print('PASS', kind, 'm!=0: one original quadratic excludes the last D3 candidate.',
              flush=True)
    if args.json:
        args.json.write_text(json.dumps(dict(date='2026-12-03', version=1,
            scope='finite g12=0; node detG=r/tau, cusp traceA=1-1/tau',
            exclusions_claimed=False, linear_frames=results,
            quartic_dependence_deformations=deformations,
            three_generator_support=rank_one_exclusions),
            ensure_ascii=False, indent=2)+'\n')


if __name__ == '__main__':
    main()
