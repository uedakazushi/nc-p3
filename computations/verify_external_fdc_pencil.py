#!/usr/bin/env python3
"""Verify the global FDC pencil coordinates from externally supplied input.

Input extends the fixed FDC `relations` and `rank_projection` JSON by
`auxiliaries` with s,t,h,k,e,d,J,A,C,G_plus,G_minus in Q(p,m,z,v).
No external coefficient table is stored here. The fixed all-domain AS theorem
is a separate input. All checks below are characteristic-zero identities.
Optional --pencil-output writes the checked relation pencil to an external
temporary input for verify_external_fourier_rank_cover.py.
"""
import argparse
from functools import lru_cache
import json
from pathlib import Path

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from exact_mpoly_backend import flint_polynomials


def rational_map(source, target, images):
    """Keep the first two variables; substitute in the last two, by groups."""
    @lru_cache(None)
    def polynomial(poly):
        groups = {}
        for powers, coefficient in poly.items():
            group = groups.setdefault(powers[2:], {})
            group[powers[:2]+(0, 0)] = coefficient
        result = target.zero
        for powers, coefficients in groups.items():
            value = target.field.new(target.field.ring.from_dict(coefficients))
            result += value*images[0]**powers[0]*images[1]**powers[1]
        return result

    def fraction(value):
        denominator = polynomial(value.denom)
        assert denominator
        return polynomial(value.numer)/denominator
    return fraction


def verify(data, output=None):
    source = sp.QQ.frac_field('p', 'm', 'z', 'v')
    target = sp.QQ.frac_field('p', 'm', 'eta', 'xi')
    p0, m0, z0, v0 = source.gens
    p, m, eta, xi = target.gens

    def parse(text):
        expression = sp.sympify(text)
        assert not expression.has(sp.Float)
        return source.from_sympy(expression)

    aux = {name: parse(value) for name, value in data['auxiliaries'].items()}
    s0, t0, h0, k0 = (aux[name] for name in ('s', 't', 'h', 'k'))
    assert s0+t0 == p0 and s0-t0 == m0
    assert 64*h0+16*p0*p0 == source.one
    assert 64*k0+16*m0*m0 == source.one
    s, t = (p+m)/2, (p-m)/2
    h, k = (1-16*p*p)/64, (1-16*m*m)/64
    g, ell = p-m*eta, m*h-k*p*eta
    z, v = (xi+k)/s, (xi*ell/g-k*k)/s
    forward = rational_map(source, target, (z, v))
    backward = rational_map(target, source, (aux['J']/aux['d'], aux['A']))
    assert backward(z) == z0 and backward(v) == v0
    assert forward(aux['J']/aux['d']) == eta
    assert forward(aux['A']) == xi
    assert forward(aux['e']) == xi*ell/(s*g)
    assert forward(aux['d']) == t*xi/(16*g)
    assert forward(aux['C']) == -2*t*xi*eta/g
    divisors = []
    for epsilon, name in ((1, 'G_plus'), (-1, 'G_minus')):
        beta, theta = 4*m+epsilon, 4*p-epsilon
        hh = theta-beta*eta
        divisor = t*hh*hh*xi+epsilon*beta*g*(k*theta*hh-4*beta*ell)
        assert forward(aux[name]) == 4*t*xi*divisor/(s*g*g)
        assert divisor.numer.degree(3) <= 1 and divisor.denom.degree(3) == 0
        divisors.append(divisor)

    rows = [[forward(parse(value)) for value in row] for row in data['relations']]
    assert len(rows) == 6 and all(len(row) == 16 for row in rows)
    denominator = rows[4][7]-rows[4][13]
    assert denominator == 2*k
    multiplier = (rows[5][7]-rows[5][13])/denominator
    rows[5] = [a-multiplier*b for a, b in zip(rows[5], rows[4])]
    base_units = [s, t, h, k, p, eta, g, ell]
    factors = set()
    for unit in base_units:
        coefficient, factorization = unit.numer.factor_list()
        product = target.field.ring.ground_new(coefficient)
        for factor, exponent in factorization:
            product *= factor**exponent
            factors.add(factor.monic())
        assert product == unit.numer

    def base_unit(poly):
        if not poly:
            return False
        for factor in factors:
            while True:
                quotient, remainder = poly.div(factor)
                if remainder:
                    break
                poly = quotient
        return poly.is_ground

    assert all(base_unit(value.denom) for row in rows for value in row)
    degrees = [(max(-1 if not q else int(q.numer.degree(3)) for q in row),
                max(int(q.denom.degree(3)) for q in row)) for row in rows]
    assert all(numerator <= 1 and denominator == 0 for numerator, denominator in degrees)
    projection = [[forward(parse(value)) for value in row] for row in data['rank_projection']]
    assert len(projection) == 6 and all(len(row) == 16 for row in projection)
    assert all(value.numer.is_ground and value.denom.is_ground
               for row in projection for value in row)
    matrix = DomainMatrix(rows, (6, 16), target)
    chart = DomainMatrix(projection, (6, 16), target)
    assert (matrix*chart.transpose()).det() == target.convert(-2)
    if output:
        units = base_units+[xi]+divisors
        result = {
            'parameters': ['p', 'm', 'eta', 'xi'],
            'relations': [[str(target.to_sympy(q)) for q in row] for row in rows],
            'rank_projection': [[str(target.to_sympy(q)) for q in row] for row in projection],
            'unit_polynomials': [str(target.to_sympy(target.field.new(q.numer))) for q in units],
            'expected_ranks': [61, 114, 61], 'rational_character_blocks': True,
            'factor_unit_polynomials': True, 'localized_unit_arithmetic': True,
            'unit_elimination_only': True, 'prime': 97, 'sqrt_minus_one': 22, 'samples': []}
        Path(output).write_text(json.dumps(result, indent=2)+'\n')
    return {'field': 'Q(p,m,eta,xi)', 'inverse_coordinate_maps': 'PASS',
            'all_AS_divisor_identities': 'PASS', 'relation_column_degrees': degrees,
            'projection_determinant': '-2', 'result': 'PASS',
            'limits': 'No all-domain Fourier rank certificate; fixed AS theorem is a separate input.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True)
    parser.add_argument('--pencil-output', help='External temporary path for the checked pencil input.')
    args = parser.parse_args()
    with flint_polynomials():
        print(json.dumps(verify(json.loads(Path(args.input).read_text()), args.pencil_output), indent=2))
