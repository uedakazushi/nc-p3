#!/usr/bin/env python3
"""Uniform nodal noncyclic support for a finite nonzero repeated root.

2026-12-03 / v1.  The direction space <1+t^3,t,t^2> stays fixed.
r!=0, lambda!=0,+/-1, tau=r/lambda^2, double root h, with h!=0.
The original degree-one/two relations are regenerated and audited.  Every
minor identity uses the actual original minors, without dividing out a
parameter content.  All denominator-zero fibres are covered explicitly.
This checks a set-theoretic upper bound for D2, not its scheme structure,
window existence, novelty, formal proof, or an all-degree AS criterion.
"""
from __future__ import annotations
import argparse
import json
from itertools import combinations_with_replacement
from pathlib import Path
import sympy as s
from cubic_cone_genus_two_ramified_repeated_root_relations import relations
from cubic_cone_genus_two_ramified_residual_root_support import (
    mixed_minors_ring, homogeneous_membership, cubic_support_memberships,
    assert_denominator_supported)


ORDER = [13, 6, 15, 5, 4, 3, 8, 14, 9, 2, 12, 0, 1, 7, 11, 10]


def verify():
    linear, quadratic = relations('node',1), relations('node',2)
    D = linear['data']
    r, lam, h = D['parameters']
    a, b, c, d, e = D['variables']
    A, E, u = s.symbols('A E u')
    n, rho, sigma, eta, zeta = D['constants']
    m, j = 2*h, h*h
    kappa = lam/r
    nu = -lam*(lam-1)*(lam**2+r**3)/r**3
    beta = s.cancel(sigma/(n*rho))
    assert s.cancel(beta-(r**3+lam**3)/(r*(r**3+lam))) == 0
    assert s.cancel(beta+kappa-(lam+1)*(r**3+lam**2)/(r*(r**3+lam))) == 0
    shift = {a: A+j*b/n**2, e: E+j*b/n}
    L = linear['matrix'].subs(shift, simultaneous=True).applyfunc(s.cancel)
    N = quadratic['matrix'].subs(shift, simultaneous=True).applyfunc(s.cancel)
    variables, parameters = (A, b, c, d, E), (r, lam, h)
    base = r*lam*(lam-1)*(lam+1)
    ell = n*rho*A-sigma*E
    Q = c*c-m*c*d/n+j*d*d/n**2-nu*d*E
    F = (A+j*b/n**2)*d*d+b*c*c
    targets = [E*b*b, E*c*(A+kappa*E), E*d*(A+kappa*E),
               E*Q, d*Q, F+kappa*E*d*d]
    linear_denominators = cubic_support_memberships(
        L, variables, parameters, targets, column_order=ORDER)
    assert_denominator_supported(linear_denominators[0], base*m*(lam+r**3), parameters)
    for denominator in linear_denominators[1:]:
        assert_denominator_supported(denominator, base, parameters)

    # This particular original minor avoids a spurious factor arising from
    # selecting the first of several parameter-proportional representatives.
    Ctarget = b*b*(n*n*A+2*h*h*b)**2
    Cmatrix = L.extract((0, 1, 2), (2, 3)).row_join(N.extract((0, 1, 2), (0,)))
    Cminor = s.factor(Cmatrix.subs({c: 0, d: 0, E: 0}).det())
    Ccoefficient = lam**11*r*(lam-1)*(lam+1)*(lam+r**3)
    assert s.cancel(Cminor-Ccoefficient*Ctarget) == 0
    curve_certificates = [{'curve': 'C', 'original_rows': [0, 1, 2],
        'original_linear_columns': [2, 3], 'original_quadratic_column': 0,
        'coefficient': str(s.factor(Ccoefficient)), 'identity': 'PASS'}]
    denominators = {}
    for name, sub, remaining, target, extras in [
        ('D', {b: 0, d: 0, E: 0}, (A, c), c**4, []),
        ('E', {b: 0, c: 0, d: 0}, (A, E), A*E*E*ell, []),
        ('K', {A: -kappa*E, b: 0}, (c, d, E), E**4,
         [Q*s.prod(xx) for xx in combinations_with_replacement((c, d, E), 2)])]:
        ring, polynomials = mixed_minors_ring(L, N, sub, remaining, parameters)
        polynomials += [ring.from_expr(s.cancel(q)) for q in extras]
        denominator, _ = homogeneous_membership(polynomials, target, ring, remaining, 4)
        allowed = base*(lam**2+r**3) if name == 'K' else base
        assert_denominator_supported(denominator, allowed, parameters)
        denominators[name] = denominator
        curve_certificates.append({'curve': name, 'target': str(s.factor(target)),
                                   'denominator': str(denominator), 'identity': 'PASS'})

    # The entire exceptional curve nu=0 has the inverse parametrisation
    # u=-lambda/r, r=-u^2, lambda=u^3, with u!=0 and u^6!=1.
    nu_substitution = {r: -u*u, lam: u**3}
    assert s.cancel(nu.subs(nu_substitution, simultaneous=True)) == 0
    assert s.cancel(kappa.subs(nu_substitution, simultaneous=True)+u) == 0
    assert s.cancel(beta.subs(nu_substitution, simultaneous=True)-u) == 0
    Lnu = L.subs(nu_substitution, simultaneous=True).applyfunc(s.cancel)
    Nnu = N.subs(nu_substitution, simultaneous=True).applyfunc(s.cancel)
    Qnu = (c+h*u**4*d)**2
    assert s.cancel(Q.subs(nu_substitution, simultaneous=True)-Qnu) == 0
    ring, polynomials = mixed_minors_ring(Lnu, Nnu, {A: u*E, b: 0},
                                          (c, d, E), (u, h))
    polynomials += [ring.from_expr(Qnu*s.prod(xx))
                    for xx in combinations_with_replacement((c, d, E), 2)]
    nu_certificates = []
    for target in (c*E**3, d*E**3):
        denominator, _ = homogeneous_membership(polynomials, target, ring, (c, d, E), 4)
        assert_denominator_supported(denominator, u*(u**6-1), (u, h))
        nu_certificates.append({'target': str(target), 'denominator': str(denominator),
                                'all_h_identity': 'PASS'})

    # The new rho=0 branch is lambda=-r^3, r!=0 and r^6!=1.
    # Eb^2 must be replaced by E^2b; the other five linear certificates,
    # and the D/E/K certificates, have coefficients regular on this branch.
    Lrho = L.subs(lam, -r**3).applyfunc(s.cancel)
    rho_denominator = cubic_support_memberships(
        Lrho, variables, (r, h), [E*E*b], column_order=ORDER)[0]
    rho_base = r*(r**6-1)
    assert_denominator_supported(rho_denominator, rho_base, (r, h))
    for denominator in linear_denominators[1:]+list(denominators.values()):
        specialized = s.factor(denominator.subs(lam, -r**3))
        assert specialized != 0
        assert_denominator_supported(specialized, rho_base, (r, h))
    assert s.cancel(rho.subs(lam, -r**3)) == 0
    assert s.cancel(sigma.subs(lam, -r**3)+(r**6-1)**2/r**8) == 0
    assert s.cancel(nu.subs(lam, -r**3)+r**3*(r**3+1)**2) == 0

    return {'date': '2026-12-03', 'version': 1,
        'scope': 'node; r!=0; lambda!=0,+/-1; tau=r/lambda^2; finite repeated root h!=0',
        'original_relation_frames': 'regenerated; original maximal minors and identities audited',
        'linear_column_order': ORDER,
        'six_linear_identity_denominators': [str(q) for q in linear_denominators],
        'curve_certificates': curve_certificates,
        'nu_zero_parametrisation': {'r': '-u^2', 'lambda': 'u^3', 'inverse': '-lambda/r',
            'domain': 'u!=0 and u^6!=1', 'certificates': nu_certificates},
        'rho_zero_certificate': {'lambda': '-r^3', 'domain': 'r!=0 and r^6!=1',
            'new_linear_target': 'E^2*b', 'denominator': str(rho_denominator),
            'other_five_linear_and_D_E_K_identities_specialise': 'PASS',
            'cover': 'L_h union C union {P1}, C={c=d=E=0}',
            'quadratic_restriction_dimension_bound': 6,
            'cubic_restriction_dimension_bound': 8},
        'rho_nonzero_cover': 'L_h union {P0,P1,P2}',
        'rho_nonzero_cubic_restriction_dimension_bound': 7,
        'rho_nonzero_quadratic_restriction_dimension_bound': 6,
        'limits': 'Set-theoretic source support upper bounds; no assertion of window existence or AS sufficiency.'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    result = verify()
    if args.json:
        args.json.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    print('PASS: all nodal double centres, a finite nonzero repeated root, and both rho strata.')


if __name__ == '__main__':
    main()
