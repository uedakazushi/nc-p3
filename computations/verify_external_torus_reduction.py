#!/usr/bin/env python3
"""Check a coefficient-independent torus reduction of external AS4 rows.

Input: six `relations` of length16, `weights` on the four letters,
`parameters`, `nakayama_exponents`,
`torus_parameter_exponent`, `expected_exponents`, and optionally
`cyclotomic_order` (default16), `root_symbol` (default v).
Optional `rank_columns` chooses a fixed six-column chart when the generic
RREF chart has extra zeros on the allowed domain.
Optional `unit_polynomials` specifies the nonvanishing domain; by default
all parameters are inverted, preserving the original Laurent mode. An
empty list permits every affine parameter value. Every coefficient
denominator and a selected rank-six minor must be units in this localization.
Thus the certificate includes every permitted parameter,
not just its generic point. The AS hypothesis is supplied separately;
the top-character lemma then identifies its character with determinant.
No external presentation or coefficient table is retained in this file.
"""
import argparse
import json
from pathlib import Path
import sympy as sp
from sympy.polys.matrices import DomainMatrix


def certificate(data):
    order = data.get('cyclotomic_order', 16)
    x = sp.Symbol('_cyclotomic_variable')
    root = sp.CRootOf(sp.cyclotomic_poly(order, x), 0)
    base = sp.QQ.algebraic_field(root)
    parameters = [sp.Symbol(p) for p in data.get('parameters', [])]
    field = base.frac_field(*parameters) if parameters else base
    names = {data.get('root_symbol', 'v'): root}
    names.update({str(p): p for p in parameters})

    def parse(value):
        expression = sp.sympify(value, locals=names)
        assert not expression.has(sp.Float)
        return field.from_sympy(expression)

    unit_strings=data.get('unit_polynomials',list(map(str,parameters)))
    units=[parse(v) for v in unit_strings]
    assert all(v and (not parameters or v.denom.is_ground) for v in units)

    def polynomial_unit(poly):
        if not poly:return False
        for unit in units:
            while True:
                common=poly.gcd(unit.numer)
                if common.is_ground:break
                poly=poly.exquo(common)
        return poly.is_ground

    def localized_unit(value):
        if not value:
            return False
        if not parameters:
            return True
        return polynomial_unit(value.numer) and polynomial_unit(value.denom)

    rows = [[parse(v) for v in row] for row in data['relations']]
    assert len(rows) == 6 and all(len(row) == 16 for row in rows)
    if parameters:
        assert all(polynomial_unit(v.denom) for row in rows for v in row)
    matrix = DomainMatrix(rows, (6,16), field).to_sparse()
    _, pivots = matrix.rref()
    assert len(pivots) == 6
    chart=data.get('rank_columns',list(pivots))
    assert len(chart)==6 and len(set(chart))==6
    assert all(isinstance(j,int) and 0<=j<16 for j in chart)
    assert localized_unit(matrix.extract(range(6), chart).det())
    weights = data['weights']
    assert len(weights) == 4 and all(isinstance(n,int) for n in weights)
    # Each supplied row is homogeneous. This survives any vanishing
    # numerator at an exceptional value; the unit minor preserves rank6.
    row_weights = []
    for row in rows:
        degrees = {weights[j//4]+weights[j%4] for j,v in enumerate(row) if v}
        assert len(degrees) == 1
        row_weights.append(degrees.pop())
    exponent = data['torus_parameter_exponent']
    assert isinstance(exponent,int)
    source = data['nakayama_exponents']
    assert len(source) == 4 and all(isinstance(n,int) for n in source)
    character = sum(weights)*exponent
    target = [(n+4*exponent*w-character) % order for n,w in zip(source,weights)]
    assert target == data['expected_exponents']
    assert all(4*n % order == 0 for n in target)
    return {'field':str(field),
            'nonzero_parameters':[str(p) for p in parameters if str(p) in unit_strings],
            'inverted_parameter_polynomials':unit_strings,
            'all_parameter_rank_six_pivots':list(chart),
            'torus_weights':weights, 'relation_weights':row_weights,
            'top_weight_by_character_lemma':sum(weights),
            'target_nakayama_exponents':target,
            'all_allowed_parameters_and_cyclotomic_conjugates':True,
            'scope':'AS and source Nakayama are external hypotheses; exact all-parameter automorphism and spectral reduction.'}


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',required=True)
    args=parser.parse_args()
    print(json.dumps({'status':'PASS',**certificate(json.loads(Path(args.input).read_text()))},indent=2))
