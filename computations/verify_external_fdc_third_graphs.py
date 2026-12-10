#!/usr/bin/env python3
"""Reduce the third FDC triangular rank defect to four explicit graphs.

Input is the externally exported 42 nonzero upper three-minors (the other158
were checked identically zero). Factors and source coefficients are not stored.
Every factor exclusion uses an exact localized lift. Resultants and graph
equations are checked over Q. This does not assert the rank of the full matrix.
"""
import argparse
import json
from pathlib import Path

import sympy as sp
from flint import fmpq_mpoly, fmpq_mpoly_ctx

from verify_external_factor_exclusions import verify


def certify(data):
    assert data['parameters'] == ['p', 'm', 'eta', 'xi']
    minors = data['blocks'][0]['minors']
    assert len(minors) == 42
    polynomials = [record['polynomial'] for record in minors]
    cover = verify(dict(parameters=data['parameters'], unit_polynomials=data['unit_polynomials'],
                        product_generators=polynomials, max_power=1))
    expected = [[0, 1], [0, 2], [0, 5], [2, 4], [2, 5], [1, 2, 7], [2, 6, 7]]
    assert cover['factor_count'] == 8 and cover['minimal_transversals'] == expected
    for i in (1, 5, 6):
        assert cover['exclusions']['ideals'][i]['result'] == 'CERTIFIED_EXCLUSION'
    context = fmpq_mpoly_ctx.get(data['parameters'], ordering='lex')
    factors = []
    for text in polynomials:
        for factor, exponent in fmpq_mpoly(text.replace('**', '^'), context).factor()[1]:
            factor = factor/factor.leading_coefficient()
            if factor not in factors:
                factors.append(factor)
    p, m, eta, xi = sp.symbols('p m eta xi')
    symbols = (p, m, eta, xi)
    f = [sp.Poly(sp.sympify(str(v).replace('^', '**')), *symbols).clear_denoms()[1]
         .primitive()[1].as_expr() for v in factors]
    assert f[3] == 16*p**2-16*m**2*eta+eta-1 and f[4] == m
    A, B, C, D = [f[i] for i in (0, 1, 2, 5)]
    L = -16*eta*m**2*p+eta*p+16*m*p**2-m
    resultant_pairs = [
        (A, B, -512*(p-m)**2*(p+m)**2*(16*m*p-1)),
        (A, D, -512*m*(p-m)*(p+m)*L),
        (C, D, -512*(p-m)*(p+m)*(p-eta*m)*(16*m*p+1)*L)]
    for first, second, expected_value in resultant_pairs:
        assert sp.expand(sp.resultant(first, second, xi)-expected_value) == 0
    graph_checks = [
        (A.subs(m, 0), -p*(32*(eta+1)*xi+1)),
        (C.subs(m, 0), -eta*p*(32*(16*p**2-eta-1)*xi-1)),
        (B.subs(m, 1/(16*p)),
         (16*p**2-eta)*(4*p-1)**2*(4*p+1)**2*(512*p**2*xi-1)/(4096*p**5)),
        (C.subs(m, -1/(16*p)),
         -(16*p**2-1)*(512*eta*p**2*(16*p**2+1)*xi
           +(16*p**2-1)*(eta+16*p**2))/(256*p**3))]
    for first, second in graph_checks:
        assert sp.cancel(first-second) == 0
    return {'field': 'Q', 'exact_factor_cover': 'PASS',
            'factor_count': 8, 'minimal_transversals': expected,
            'excluded_transversals': [expected[i] for i in (1, 5, 6)],
            'resultant_identities': 3, 'graph_identities': 4,
            'remaining_graphs': [
                {'m': '0', 'xi': '-1/(32*(eta+1))'},
                {'m': '0', 'xi': '1/(32*(16*p**2-eta-1))'},
                {'m': '1/(16*p)', 'xi': '1/(512*p**2)'},
                {'m': '-1/(16*p)',
                 'xi': '-(16*p**2-1)*(eta+16*p**2)/(512*eta*p**2*(16*p**2+1))'}],
            'result': 'CERTIFIED_GRAPH_CONTAINMENT',
            'limits': 'Uses the retained full-base units; rank on the four graphs remains a separate check.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True)
    args = parser.parse_args()
    print(json.dumps(certify(json.loads(Path(args.input).read_text())), indent=2))
