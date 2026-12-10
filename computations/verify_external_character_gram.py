#!/usr/bin/env python3
"""Verify a supplied whole-family top Gram and diagonal twist character.

External JSON supplies six relation rows, a symmetric6x6 Gram, parameter
names, localization polynomials, six pivot columns, four integer weights,
a cyclotomic order (dividing4), and a top character exponent. No source
coefficients are retained here. Full cyclicity and adjacent rank6 are
verified over Q(i)(parameters); source all-degree AS is a separate input.
"""
import argparse
from itertools import product
import json
from pathlib import Path
import sympy as sp


def certificate(data):
    parameters = tuple(sp.Symbol(n) for n in data['parameters'])
    assert parameters and len(set(parameters)) == len(parameters)
    local = {str(p): p for p in parameters} | {'I': sp.I}
    def parse(value):
        v = sp.cancel(sp.sympify(value, locals=local))
        assert not v.has(sp.Float) and v.free_symbols <= set(parameters)
        return v
    units = [sp.Poly(parse(v), *parameters, domain=sp.QQ_I)
             for v in data['unit_polynomials']]
    assert units and all(not v.is_zero for v in units)
    def is_unit(v):
        p = sp.Poly(v, *parameters, domain=sp.QQ_I)
        if p.is_zero:
            return False
        for u in units:
            while True:
                common = p.gcd(u)
                if common.total_degree() == 0:
                    break
                p = p.exquo(common)
        return p.total_degree() == 0
    R = sp.Matrix([[parse(v) for v in row] for row in data['relations']])
    C = sp.Matrix([[parse(v) for v in row] for row in data['gram']])
    assert R.shape == (6,16) and C.shape == (6,6)
    assert C == C.T
    assert all(is_unit(sp.denom(v)) for v in list(R) + list(C))
    columns = data['pivot_columns']
    assert len(columns) == len(set(columns)) == 6
    assert all(isinstance(c, int) and 0 <= c < 16 for c in columns)
    for matrix in [R[:, columns], C]:
        det = sp.cancel(matrix.det())
        assert all(is_unit(v) for v in sp.fraction(det))
    top = [sp.cancel(v) for v in R.T*C*R]
    words = list(product(range(4), repeat=4))
    index = {q:j for j,q in enumerate(words)}
    assert all(sp.cancel(v - top[index[q[1:] + q[:1]]]) == 0
               for q,v in zip(words,top))
    order = data['cyclotomic_order']
    assert order in (2,4)
    weights, character = data['twist_exponents'], data['top_character_exponent']
    assert len(weights) == 4 and all(isinstance(n,int) for n in weights)
    assert isinstance(character,int)
    assert all(not v or (sum(weights[a] for a in q)-character) % order == 0
               for q,v in zip(words,top))
    return {'status':'PASS', 'field':'Q(i)('+','.join(map(str,parameters))+')',
            'localization':data['unit_polynomials'],
            'relation_pivot_and_gram_determinants_units':True,
            'full_256_cyclic_coefficients':True,
            'all_four_adjacent_ranks': [6]*4,
            'top_in_all_three_relation_intersections':True,
            'support_size':sum(bool(v) for v in top),
            'twist_exponents':weights,'top_character_exponent':character % order,
            'scope':'Whole-family exact top and finite-order character; no inference of all-degree AS, source exhaustion or target component membership.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True)
    args = parser.parse_args()
    print(json.dumps(certificate(json.loads(Path(args.input).read_text())),indent=2))
