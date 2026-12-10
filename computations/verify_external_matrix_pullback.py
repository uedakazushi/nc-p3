#!/usr/bin/env python3
"""Exact rational one-variable pullback of external polynomial matrices.

The input has parameters, unit_polynomials, and blocks with sector and matrix.
Replace one parameter by P/Q in the remaining parameters. The output domain
is the inverse image of the original open set, with Q inverted. No dominance,
rank, AS, or component assertion is inferred. No external coefficients live here.
"""
import argparse
import json
from math import lcm
from pathlib import Path

from flint import fmpq_mpoly, fmpq_mpoly_ctx


def pullback(data, variable, numerator, denominator):
    names = data['parameters']
    assert len(set(names)) == len(names) and variable in names and len(names) > 1
    index = names.index(variable)
    remaining = names[:index] + names[index+1:]
    source = fmpq_mpoly_ctx.get(names, ordering='lex')
    target = fmpq_mpoly_ctx.get(remaining, ordering='lex')

    def polynomial(text, context):
        assert isinstance(text, str) and '.' not in text
        return fmpq_mpoly(text.replace('**', '^'), context)

    P, Q = polynomial(numerator, target), polynomial(denominator, target)
    assert Q
    scale = lcm(*(int(v.denominator) for f in (P, Q) for v in f.to_dict().values()))
    P, Q = P*scale, Q*scale
    one = target.constant(1)

    def polynomial_image(f):
        degree = max((powers[index] for powers in f.to_dict()), default=0)
        answer = target.constant(0)
        for powers, coefficient in f.to_dict().items():
            exponent = powers[index]
            monomial = fmpq_mpoly({powers[:index]+powers[index+1:]: coefficient}, target)
            answer += monomial*P**exponent*Q**(degree-exponent)
        return answer, Q**degree

    def rational_image(text):
        parts = text.replace('**', '^').split('/')
        assert len(parts) <= 2
        a, b = polynomial_image(polynomial(parts[0], source))
        c, d = polynomial_image(polynomial(parts[1], source)) if len(parts) == 2 else (one, one)
        before_num, before_den = a*d, b*c
        assert before_den, 'Pullback lies entirely on a displayed pole'
        divisor = before_num.gcd(before_den)
        num, den = before_num/divisor, before_den/divisor
        assert num*before_den == before_num*den
        scale = lcm(*(int(v.denominator) for f in (num, den) for v in f.to_dict().values()))
        return num*scale, den*scale

    def serialize(num, den):
        return str(num) if den == one else '('+str(num)+')/('+str(den)+')'

    units = [str(Q)] if not Q.is_constant() else []
    for text in data['unit_polynomials']:
        num, den = rational_image(text)
        assert num, 'Empty inverse image of the allowed open set'
        if not num.is_constant():
            units.append(str(num))
        if not den.is_constant():
            units.append(str(den))
    blocks, count = [], 0
    for block in data['blocks']:
        matrix = [[serialize(*rational_image(text)) for text in row] for row in block['matrix']]
        assert matrix and all(len(row) == len(matrix[0]) for row in matrix)
        count += len(matrix)*len(matrix[0])
        blocks.append({'sector': block['sector'], 'matrix': matrix})
    return {'parameters': remaining, 'unit_polynomials': list(dict.fromkeys(units)) or ['1'],
            'blocks': blocks, 'pullback': {'variable': variable, 'numerator': str(P),
                'denominator': str(Q), 'matrix_entries': count,
                'polynomial_homogenization_and_cancellation': 'PASS'},
            'limits': 'Exact inverse image with the substitution denominator inverted; no rank claim.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--variable', required=True)
    parser.add_argument('--numerator', required=True)
    parser.add_argument('--denominator', required=True)
    args = parser.parse_args()
    answer = pullback(json.loads(Path(args.input).read_text()), args.variable,
                      args.numerator, args.denominator)
    Path(args.output).write_text(json.dumps(answer, indent=2)+'\n')
    print(json.dumps(answer['pullback'], indent=2))
