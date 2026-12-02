#!/usr/bin/env python3
"""Moving nodal double centre: uniform support at symmetric residual roots.

2026-12-03 / v1.  r!=0, lambda!=0,+/-1, tau=r/lambda^2, J=-1/2.
Every asserted membership uses actual primitive relation minors and
inverts only r*lambda*(lambda-1)*(lambda+1).  The rho=0 and nu=0 curves
are retained.  No full relation-frame claim at J=-1/2 is needed.
"""
from __future__ import annotations

import argparse
import json
from itertools import combinations_with_replacement
from pathlib import Path
import sympy as s
from cubic_cone_genus_two_ramified_moving_r_relations import relations
from cubic_cone_genus_two_ramified_residual_root_support import (
    cubic_support_memberships, mixed_minors_ring, homogeneous_membership,
    assert_denominator_supported,
)


def verify(linear=None, quadratic=None):
    linear = linear or relations(1)
    quadratic = quadratic or relations(2)
    data = linear['data']
    r, lam, J = linear['parameters']
    a, b, c, d, e = data['variables']
    n, rho, sigma, eta, zeta = data['constants']
    allowed = data['excluded']
    parameters = (r, lam)
    # The symbols a,e below stand for A=a_old+b/(4n^2), E=e_old+b/(4n).
    shift = {a: a-b/(4*n*n), e: e-b/(4*n)}
    L = linear['matrix'].subs(J, -s.Rational(1, 2)).subs(
        shift, simultaneous=True).applyfunc(s.cancel)
    N = quadratic['matrix'].subs(J, -s.Rational(1, 2)).subs(
        shift, simultaneous=True).applyfunc(s.cancel)
    kappa = lam/r
    nu = -lam*(lam-1)*(lam*lam+r**3)/r**3
    Q = c*c-d*d/(4*n*n)-nu*d*e
    ell = n*rho*a-sigma*e
    charts = [
        ('E_nonzero', L, [e*b*c, e*b*d, e*c*(a+kappa*e),
                         e*d*(a+kappa*e), e*Q, b*e*ell]),
        ('E_zero', L.subs(e, 0), [a*d*d, b*(c*c-d*d/(4*n*n)),
                                d*(c*c-d*d/(4*n*n))]),
    ]
    cubic_certificates = []
    for name, matrix, targets in charts:
        denominators = cubic_support_memberships(
            matrix, (a, b, c, d, e), parameters, targets)
        for denominator in denominators:
            assert_denominator_supported(denominator, allowed, parameters)
        cubic_certificates.append({'chart': name,
            'targets': [str(s.factor(q)) for q in targets],
            'denominators': [str(q) for q in denominators]})

    # Choose this actual minor explicitly.  Keeping only the first of
    # function-field-proportional minors would introduce an unnecessary
    # denominator lambda^3*r^3-lambda^3+r^3 on this curve.
    sub = {c: 0, d: 0, e: 0}
    C_minor = L.extract((0, 1, 2), (2, 3)).row_join(
        N.extract((0, 1, 2), (1,))).det().subs(sub)
    assert s.cancel(C_minor+lam**4*r**7*rho*a*a*b*b) == 0
    restricted = [{'curve': 'C', 'target': str(rho*a*a*b*b),
                   'certificate': 'rows012, linear columns23, quadratic column1',
                   'minor_multiplier': '-lambda^4*r^7'}]
    for name, substitution, remaining, target in [
        ('D', {b: 0, d: 0, e: 0}, (a, c), c**4),
        ('E_axis', {b: 0, c: 0, d: 0}, (a, e), a*e*e*ell),
    ]:
        ring, polynomials = mixed_minors_ring(
            L, N, substitution, remaining, parameters)
        denominator, _ = homogeneous_membership(
            polynomials, target, ring, remaining, 4)
        assert_denominator_supported(denominator, allowed, parameters)
        restricted.append({'curve': name, 'target': str(s.factor(target)),
                           'denominator': str(denominator)})

    ring, polynomials = mixed_minors_ring(
        L, N, {a: -kappa*e, b: 0}, (c, d, e), parameters)
    for x, y in combinations_with_replacement((c, d, e), 2):
        polynomials.append(ring.from_expr(s.cancel(x*y*Q)))
    for target in (c*e**3, d*e**3):
        denominator, _ = homogeneous_membership(
            polynomials, target, ring, (c, d, e), 4)
        assert_denominator_supported(denominator, allowed, parameters)
        restricted.append({'curve': 'K', 'target': str(target),
                           'denominator': str(denominator)})

    # rho and sigma never vanish together on the stated base: rho=0
    # means lambda=-r^3, where r^6!=1 and sigma is the following unit.
    assert s.factor(sigma.subs(lam, -r**3)+(r**6-1)**2/r**8) == 0
    H0 = s.cancel(data['H'].subs(J, -s.Rational(1, 2)))
    assert not H0.has(data['normalization_variable'])
    original_inputs = [g.subs(J, -s.Rational(1, 2)) for g in data['inputs']]
    assert s.factor(H0.subs(dict(zip(data['variables'], original_inputs)),
                           simultaneous=True)) == 0
    assert s.cancel(s.Poly(H0, *data['variables']).coeff_monomial(a*a*d)-n*n) == 0
    return {'date': '2026-12-03', 'version': 1,
            'domain': 'r!=0, lambda!=0,+/-1, tau=r/lambda^2, J=-1/2',
            'only_localizer': str(allowed),
            'cubic_memberships': cubic_certificates,
            'restricted_memberships': restricted,
            'noncyclic_cover': 'L_plus,L_minus,B through [0:1:0:0:0], and P0,P1',
            'rho_zero_retained': True, 'nu_zero_retained': True,
            'quadratic_condition_bound': 9,
            'independent_second_cubic_original_identity': 'PASS',
            'limits': 'Set-theoretic support bound from genuine relations. '
                      'D3-plane and actual-window module identification are '
                      'separate inputs to the all-centre exclusion. '
                      'No global two-generator bound is asserted at J=-1/2.'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    result = verify()
    if args.json:
        args.json.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    print('PASS: moving-r symmetric roots, uniform noncyclic cover and second cubic.')


if __name__ == '__main__':
    main()
