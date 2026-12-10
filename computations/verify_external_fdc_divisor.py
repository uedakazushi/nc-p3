#!/usr/bin/env python3
"""Exact global coordinates on the FDC base divisor Delta=0.

The coordinate and deleted-root identities use only public formulas. Optional
external input is a previously checked FDC pencil in p,m,eta,xi. Its private
relation coefficients are pulled back, checked for base-unit poles and affine
xi degree, and optionally written to an external temporary file. This does
not infer AS regularity or full Fourier rank from finite-degree tests.
"""
import argparse
import json
from pathlib import Path

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from exact_mpoly_backend import flint_polynomials


def verify(data=None, output=None, residual_first=None):
    target = sp.QQ.frac_field('g', 'eta', 'xi')
    g, eta, xi = target.gens
    p = (16*g*g+1-eta*eta)/(32*g)
    m = (1-eta*eta-16*g*g)/(32*g*eta)
    assert p-m*eta == g
    assert 16*p*p-16*m*m*eta*eta+eta*eta-1 == 0
    source_base = sp.QQ.frac_field('p', 'm', 'eta')
    p0, m0, e0 = source_base.gens
    g0 = p0-m0*e0
    delta = 16*p0*p0-16*m0*m0*e0*e0+e0*e0-1
    assert (16*g0*g0+1-e0*e0)/(32*g0)-p0 == -delta/(32*g0)
    assert (1-e0*e0-16*g0*g0)/(32*g0*e0)-m0 == -delta/(32*g0*e0)

    s, t = (p+m)/2, (p-m)/2
    h, k = (1-16*p*p)/64, (1-16*m*m)/64
    ell = m*h-k*p*eta
    assert h == k*eta*eta and ell == -k*eta*g
    base_factors = [g, eta, eta-1, eta+1, 16*g*g-eta*eta+1]
    base_factors += [4*g+sign*eta+offset for sign in (-1, 1) for offset in (-1, 1)]
    allowed = {str(f.numer.monic()): f.numer.monic() for f in base_factors}

    def polynomial_unit(poly):
        if not poly:
            return False
        for factor in allowed.values():
            while True:
                quotient, remainder = poly.div(factor)
                if remainder:
                    break
                poly = quotient
        return poly.is_ground

    def base_unit(value):
        return polynomial_unit(value.numer) and polynomial_unit(value.denom)

    actual_factors = set()
    for value in (s, t, h, k, p, eta, g, ell):
        for poly in (value.numer, value.denom):
            coefficient, factors = poly.factor_list()
            product = target.field.ring.ground_new(coefficient)
            for factor, exponent in factors:
                product *= factor**exponent
                actual_factors.add(str(factor.monic()))
            assert product == poly
    assert actual_factors == set(allowed)

    roots, divisors = [], []
    for epsilon in (1, -1):
        beta, theta = 4*m+epsilon, 4*p-epsilon
        hh = theta-beta*eta
        assert hh == 4*g-epsilon*(eta+1)
        assert base_unit(t*hh*hh)
        constant = epsilon*beta*g*(k*theta*hh-4*beta*ell)
        root = -constant/(t*hh*hh)
        roots.append(root)
        divisors.append(t*hh*hh*xi+constant)
        assert divisors[-1] == t*hh*hh*(xi-root)
    difference = (eta-1)**2*(4*g-eta-1)*(4*g+eta+1)/(256*eta*eta*g*(eta+1))
    assert roots[0]-roots[1] == difference and base_unit(difference)
    lam = (eta+4*g-1)*(eta*eta+4*eta*g-12*g-1)/(16*g*(eta-1)**2)
    assert -roots[1]/difference == lam
    assert lam-1 == (4*g-eta+1)*(1-eta*eta+4*eta*g-12*g)/(16*g*(eta-1)**2)
    # tau=(xi-rho_minus)/difference; no inversion of lambda or lambda-1.
    tau = (xi-roots[1])/difference
    assert xi == difference*(tau-lam)
    assert xi-roots[0] == difference*(tau-1)
    assert xi-roots[1] == difference*tau
    for value, expected in ((sp.Rational(-15, 4), 0), (sp.Rational(15, 4), 1)):
        point = {sp.Symbol('g'): value, sp.Symbol('eta'): 4}
        assert all(target.to_sympy(unit).subs(point) != 0 for unit in base_factors)
        assert target.to_sympy(lam).subs(point) == expected
    result = {'coordinate_inverse_mod_delta': 'PASS', 'base_unit_factors': len(allowed),
              'deleted_roots_distinct_on_entire_base': 'PASS',
              'normalized_punctures': ['0', '1', 'lambda'],
              'lambda_zero_or_one': 'allowed'}

    if residual_first is not None:
        assert residual_first['parameters'] == ['g', 'eta', 'xi']
        block = residual_first['blocks'][0]
        assert block['sector'] == 0 and block['unit_pivots'] == 60
        assert block['rows'] == 6 and block['columns'] == 1
        entries = [target.from_sympy(sp.sympify(row[0])) for row in block['matrix']]
        aa = eta*eta+16*g*g-1
        bb = (4*g+1)*(eta*eta-1)+16*eta*g*g
        assert base_unit(entries[3]/aa) and base_unit(entries[1]/bb)
        assert bb-(4*g+1)*aa == -16*g*g*(4*g-eta+1)
        assert base_unit(bb-(4*g+1)*aa)
        result['previously_certified_first_remainder_unit_ideal'] = 'PASS'

    if data is None:
        return result
    assert data['parameters'] == ['p', 'm', 'eta', 'xi']
    source = sp.QQ.frac_field(*data['parameters'])
    images, powers = [p, m], [{0: target.one}, {0: target.one}]

    def power(j, exponent):
        if exponent not in powers[j]:
            powers[j][exponent] = images[j]**exponent
        return powers[j][exponent]

    def polynomial(poly):
        groups = {}
        for exponents, coefficient in poly.items():
            groups.setdefault(exponents[:2], {})[(0,)+exponents[2:]] = coefficient
        answer = target.zero
        for (a, b), coefficients in groups.items():
            value = target.field.new(target.field.ring.from_dict(coefficients))
            answer += value*power(0, a)*power(1, b)
        return answer

    def forward(text):
        expression = sp.sympify(text)
        assert not expression.has(sp.Float)
        value = source.from_sympy(expression)
        denominator = polynomial(value.denom)
        assert denominator
        return polynomial(value.numer)/denominator

    units = [forward(value) for value in data['unit_polynomials']]
    assert len(units) == 11 and all(base_unit(value) for value in units[:8])
    assert units[8] == xi
    assert all(base_unit(a/b) for a, b in zip(units[9:], divisors))
    relations = [[forward(value) for value in row] for row in data['relations']]
    projection = [[forward(value) for value in row] for row in data['rank_projection']]
    assert len(relations) == len(projection) == 6
    assert all(len(row) == 16 for row in relations+projection)
    assert all(polynomial_unit(value.denom) and value.numer.degree(2) <= 1
               and value.denom.degree(2) == 0 for row in relations for value in row)
    projected = [[sum((projection[i][k]*relations[j][k] for k in range(16)), target.zero)
                  for j in range(6)] for i in range(6)]
    determinant = DomainMatrix(projected, (6, 6), target).det()
    assert determinant == -2
    if output:
        exported = {key: value for key, value in data.items()
                    if key not in ('relations', 'rank_projection', 'parameters', 'unit_polynomials', 'samples')}
        exported.update(parameters=['g', 'eta', 'xi'],
                        relations=[[str(value) for value in row] for row in relations],
                        rank_projection=[[str(value) for value in row] for row in projection],
                        unit_polynomials=[str(value.numer) for value in [g, eta]+units],
                        samples=[{'values': [5, 59, 1]}], pencil_preserving_variable='xi',
                        pencil_staircase=True, fractional_residue=True, unit_elimination_only=True)
        Path(output).write_text(json.dumps(exported, indent=2)+'\n')
    return result | {'affine_relation_entries': 96, 'rank_projection_determinant': str(determinant),
                     'relation_numerator_terms': sum(len(value.numer) for row in relations for value in row),
                     'pullback': 'PASS'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', help='External previously checked global FDC pencil.')
    parser.add_argument('--pencil-output', help='External temporary path for the pulled-back pencil.')
    parser.add_argument('--residual-first', help='External first block, already certified by the Fourier verifier.')
    args = parser.parse_args()
    with flint_polynomials():
        print(json.dumps(verify(json.loads(Path(args.input).read_text()) if args.input else None,
                                args.pencil_output,
                                json.loads(Path(args.residual_first).read_text()) if args.residual_first else None),
                         indent=2))
