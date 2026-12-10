#!/usr/bin/env python3
"""Verify the global FDC pencil coordinates from externally supplied input.

Input extends the fixed FDC `relations` and `rank_projection` JSON by
`auxiliaries` with s,t,h,k,e,d,J,A,C,G_plus,G_minus in Q(p,m,z,v).
No external coefficient table is stored here. The fixed all-domain AS theorem
is a separate input. All checks below are characteristic-zero identities.
Optional --pencil-output writes the checked relation pencil to an external
temporary input for verify_external_fourier_rank_cover.py.
With --torus-coordinates, check the global fractional-linear coordinate
w=P_plus/P_minus, including degree-drop fibers, without external input.
Optional --torus-reduced-input pulls back previously certified affine
residual matrices; --pencil-output exports them for further rank reduction.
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


def verify_torus(data=None, output=None):
    field = sp.QQ.frac_field('p', 'm', 'eta', 'w')
    p, m, eta, w = field.gens
    s, t = (p+m)/2, (p-m)/2
    h, k = (1-16*p*p)/64, (1-16*m*m)/64
    g, ell = p-m*eta, m*h-k*p*eta
    aa, bb = [], []
    for epsilon in (1, -1):
        beta, theta = 4*m+epsilon, 4*p-epsilon
        hh = theta-beta*eta
        aa.append(t*hh*hh)
        bb.append(epsilon*beta*g*(k*theta*hh-4*beta*ell))
    omega = aa[0]*bb[1]-aa[1]*bb[0]
    assert omega == 1024*t*s*s*g*ell
    dd, nn = aa[0]-w*aa[1], w*bb[1]-bb[0]
    xx = nn/dd
    assert aa[0]*xx+bb[0] == w*omega/dd
    assert aa[1]*xx+bb[1] == omega/dd
    # The two inverse formulas also hold as polynomial identities.
    assert aa[1]*nn+bb[1]*dd == omega
    assert aa[0]*nn+bb[0]*dd == w*omega
    original_ratio = (aa[0]*w+bb[0])/(aa[1]*w+bb[1])
    assert (original_ratio*bb[1]-bb[0])/(aa[0]-original_ratio*aa[1]) == w
    result = {'pencil_coefficient_determinant': '1024*t*s^2*g*ell',
              'global_inverse': 'PASS', 'degree_drop_fibers': 'included',
              'torus_domain': 'w*(A_plus-w*A_minus)*(w*B_minus-B_plus) != 0',
              'limits': 'Coordinate and rank equivalence only, not a full-rank certificate.'}
    if data is None:
        return result
    assert data['parameters'] == ['p', 'm', 'eta', 'xi']
    assert data['pencil_variable'] == 'xi'
    from flint import fmpq_mpoly, fmpq_mpoly_ctx
    context = fmpq_mpoly_ctx.get(data['parameters'], ordering='lex')

    def parse(text):
        assert isinstance(text, str) and '.' not in text
        parts = text.replace('**', '^').split('/')
        assert len(parts) <= 2
        polynomials = [field.field.ring.from_dict(fmpq_mpoly(v, context).to_dict()) for v in parts]
        assert len(polynomials) == 1 or polynomials[1]
        return field.field.new(polynomials[0], polynomials[1] if len(parts) == 2 else None)

    units = [parse(v) for v in data['unit_polynomials']]
    assert len(units) >= 11 and units[8] == w
    base_units = units[:8]+units[11:]
    assert all(v and v.numer.degree(3) <= 0 and v.denom.is_ground for v in base_units)
    factors = set()
    for unit in base_units:
        coefficient, decomposition = unit.numer.factor_list()
        product = field.field.ring.ground_new(coefficient)
        for factor, exponent in decomposition:
            product *= factor**exponent
            if not factor.is_ground:
                factors.add(factor.monic())
        assert product == unit.numer

    def unit_polynomial(poly):
        if not poly:
            return False
        for factor in factors:
            while True:
                quotient, remainder = poly.div(factor)
                if remainder:
                    break
                poly = quotient
        return poly.is_ground

    def base_unit(value):
        return unit_polynomial(value.numer) and unit_polynomial(value.denom)

    assert all(base_unit(v) for v in (s, t, h, k, p, eta, g, ell, omega))
    assert all(base_unit(units[j+9]/(aa[j]*w+bb[j])) for j in range(2))
    blocks, descriptions, expected = [], [], [0, 0, 0]
    for block in data['blocks']:
        matrix = [[parse(v) for v in row] for row in block['matrix']]
        assert matrix and matrix[0] and all(len(row) == len(matrix[0]) for row in matrix)
        transformed = []
        for row in matrix:
            new_row = []
            for value in row:
                assert value.numer.degree(3) <= 1 and value.denom.degree(3) <= 0
                assert unit_polynomial(value.denom)
                coefficients = [field.field.ring.from_dict({powers[:3]+(0,): coefficient
                                for powers, coefficient in value.numer.items() if powers[3] == j})
                                for j in range(2)]
                new = (dd*field.field.new(coefficients[0])+nn*field.field.new(coefficients[1])) \
                    /field.field.new(value.denom)
                assert new.numer.degree(3) <= 1 and new.denom.degree(3) <= 0
                assert unit_polynomial(new.denom)
                new_row.append(str(new))
            transformed.append(new_row)
        sector = block['sector']
        assert sector in (0, 1, 2) and not any(v['sector'] == sector for v in blocks)
        expected[sector] = block['target_residual_rank']
        blocks.append({'sector': sector, 'matrix': transformed})
        descriptions.append({'sector': sector, 'rows': len(matrix), 'columns': len(matrix[0]),
                             'required_rank': expected[sector], 'affine_in_w': True})
    if output:
        assert dd.denom.is_ground and nn.denom.is_ground
        exported = dict(parameters=['p', 'm', 'eta', 'w'], input_reduced_blocks=blocks,
                        unit_polynomials=[str(v.numer) for v in base_units+[w, dd, nn]],
                        expected_ranks=expected, rational_character_blocks=True,
                        factor_unit_polynomials=True, localized_unit_arithmetic=True,
                        fractional_residue=True, native_rational_input=True,
                        pencil_preserving_variable='w', pencil_staircase=True,
                        unit_elimination_only=True, prime=97, sqrt_minus_one=22, samples=[])
        Path(output).write_text(json.dumps(exported, indent=2)+'\n')
    return result | {'residual_pullback': 'PASS', 'blocks': descriptions,
                     'rank_identity': 'rank(source residual)=rank(D*source residual(N/D))'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input')
    parser.add_argument('--pencil-output', help='External temporary path for the checked pencil input.')
    parser.add_argument('--torus-coordinates', action='store_true')
    parser.add_argument('--torus-reduced-input', help='External, previously certified affine residual matrices.')
    args = parser.parse_args()
    with flint_polynomials():
        if args.torus_coordinates:
            assert args.input is None
            reduced = json.loads(Path(args.torus_reduced_input).read_text()) if args.torus_reduced_input else None
            answer = verify_torus(reduced, args.pencil_output)
        else:
            assert args.input and args.torus_reduced_input is None
            answer = verify(json.loads(Path(args.input).read_text()), args.pencil_output)
        print(json.dumps(answer, indent=2))
