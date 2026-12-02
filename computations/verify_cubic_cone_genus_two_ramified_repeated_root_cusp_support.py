#!/usr/bin/env python3
"""All normalized cusp parameters with a nonzero finite residual double root.

2026-12-03 / v1.  r=1, T!=0,1, lambda=(T-1)/(2T), h!=0.
The residual cluster and original relations are constructed directly.
All extra denominator fibres T=-1,+/-1/3,-1/2 and rho=0 are certified
with h symbolic; no continuity from distinct residual roots is used.
"""
from __future__ import annotations
import argparse
import json
from itertools import combinations_with_replacement
from pathlib import Path
import sympy as s
from cubic_cone_genus_two_ramified_repeated_root_relations import relations
from cubic_cone_genus_two_ramified_residual_root_support import (
    assert_denominator_supported, cubic_support_memberships,
    homogeneous_membership, mixed_minors_ring,
)


def targets(variables, tau, h):
    A, b, c, d, E = variables
    n, rho, sigma = tau**2, (tau-1)*(5*tau+1), 3*tau*(tau-1)*(tau+1)
    kappa, nu = 1/tau, (tau-1)*(2*tau+1)/tau**2
    Q = (c-h*d/n)**2-nu*d*E
    F = (A+h*h*b/n**2)*d*d+b*c*c
    ell = n*rho*A-sigma*E
    first = E*b*b if rho != 0 else E*E*b
    cubics = [first, E*c*(A+kappa*E), E*d*(A+kappa*E), E*Q, d*Q, F+kappa*E*d*d]
    restrictions = [('D', {b: 0, d: 0, E: 0}, (A, c), c**4, []),
                    ('E_axis', {b: 0, c: 0, d: 0}, (A, E), A*E*E*ell, [])]
    if rho != 0:
        restrictions.append(('C', {c: 0, d: 0, E: 0}, (A, b), b*b*(n*n*A+2*h*h*b)**2, []))
    K_targets = [E**4] if nu != 0 else [c*E**3, d*E**3]
    extras = [Q*s.prod(pair) for pair in combinations_with_replacement((c, d, E), 2)]
    for target in K_targets:
        restrictions.append(('K', {A: -kappa*E, b: 0}, (c, d, E), target, extras))
    return cubics, restrictions


def check_chart(L, N, variables, parameters, tau, h, allowed):
    cubics, restrictions = targets(variables, tau, h)
    denominators = cubic_support_memberships(L, variables, parameters, cubics)
    for denominator in denominators:
        assert_denominator_supported(denominator, allowed, parameters)
    mixed = []
    for name, substitution, remaining, target, extra in restrictions:
        ring, polynomials = mixed_minors_ring(L, N, substitution, remaining, parameters)
        polynomials += [ring.from_expr(s.cancel(value)) for value in extra]
        denominator, _ = homogeneous_membership(polynomials, target, ring, remaining, 4)
        assert_denominator_supported(denominator, allowed, parameters)
        mixed.append({'curve': name, 'target': str(s.factor(target)), 'denominator': str(denominator)})
    return {'cubic_targets': list(map(str, cubics)), 'cubic_denominators': list(map(str, denominators)),
            'mixed_certificates': mixed}


def verify():
    linear, quadratic = relations('cusp', 1), relations('cusp', 2)
    data = linear['data']
    T, h = data['parameters']
    a, b, c, d, e = data['variables']
    A, E = s.symbols('A E')
    variables = (A, b, c, d, E)
    shift = {a: A+h*h*b/T**4, e: E+h*h*b/T**2}
    L = linear['matrix'].subs(shift, simultaneous=True).applyfunc(s.factor)
    N = quadratic['matrix'].subs(shift, simultaneous=True).applyfunc(s.factor)
    extra = (T+1)*(3*T-1)*(3*T+1)*(2*T+1)
    allowed = T*(T-1)*(5*T+1)*h*extra
    generic = check_chart(L, N, variables, (T, h), T, h, allowed)
    values = [-s.Integer(1), s.Rational(1, 3), -s.Rational(1, 3), -s.Rational(1, 2)]
    assert s.Poly(extra, T).degree() == len(set(values))
    assert all(extra.subs(T, value) == 0 for value in values)
    special = []
    for value in values:
        certificate = check_chart(L.subs(T, value), N.subs(T, value), variables, (h,), value, h, h)
        certificate['tau'] = str(value)
        special.append(certificate)
    rho_zero = -s.Rational(1, 5)
    rho_certificate = check_chart(L.subs(T, rho_zero), N.subs(T, rho_zero), variables, (h,), rho_zero, h, s.Integer(1))

    # At rho=0 the second cubic is checked on the original repeated-root
    # inputs, independently of the support computation.
    n, rho, sigma, eta, zeta = data['constants']
    AA, EE = data['A_shifted'], data['E_shifted']
    Hrho = d*data['K']+b*EE*data['ell']+2*h*b*c*(2*n*AA-eta*EE)
    Hrho = s.cancel(Hrho.subs(T, rho_zero))
    original_inputs = [value.subs(T, rho_zero) for value in data['inputs']]
    assert s.factor(Hrho.subs(dict(zip(data['variables'], original_inputs)), simultaneous=True)) == 0
    assert s.Poly(s.expand(Hrho), *data['variables']).coeff_monomial(a*a*d) == s.Rational(1, 625)
    assert s.factor((3*(T+1)/(T*(5*T+1))+1/T).subs(T, -s.Rational(1, 2))) == 0
    return {'date': '2026-12-03', 'version': 1,
            'scope': 'cusp r=1, T!=0,1, nonzero repeated residual root h',
            'generic_certificate': generic, 'extra_fibre_certificates': special,
            'rho_zero_certificate': rho_certificate,
            'rho_nonzero_cover': 'L_h union {P0,P1,P2}, L_h={E=0,c=h*d/n,A=-2*h^2*b/n^2}',
            'rho_nonzero_condition_bounds': {'quadratic': 6, 'cubic': 7},
            'rho_zero_cover': 'L_h union C union {P1}, C={c=d=E=0}',
            'rho_zero_condition_bounds': {'quadratic': 6, 'cubic': 8},
            'rho_zero_second_original_cubic': 'PASS; independent of F by a^2*d coefficient 1/625',
            'limits': 'Set-theoretic source support; source bounds and actual-window hypotheses are separate inputs.'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    result = verify()
    if args.json:
        args.json.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    print('PASS: every cusp parameter with a nonzero repeated residual root, including rho=0.')


if __name__ == '__main__':
    main()
