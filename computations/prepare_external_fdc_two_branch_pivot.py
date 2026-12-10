#!/usr/bin/env python3
"""Prepare the exact two-branch Bezout pivot on the FDC7x41 residual.

The external matrix is the transposed-back residual after53 complex pivots.
This checks the two normalized entries and their values at T=+1,-1, then
constructs a dependent column whose specified entry is1. It exports input for
verify_external_complex_rank.py; run that verifier to check all columns and
allowed denominators and obtain the new rank identity. No external coefficient
table is embedded, and no earlier pivot offset is silently imported.
"""
import argparse
import json
from pathlib import Path

from sympy import Float, QQ, symbols, sympify
from sympy.polys.fields import field


def prepare(data):
    assert data['parameters'] == ['p', 'm', 'eta', 'xi']
    assert len(data['matrix']) == 7 and all(len(row) == 41 for row in data['matrix'])
    domain, p, m, eta, xi = field('p,m,eta,xi', QQ)
    syms = symbols('p m eta xi')
    names = dict(zip(data['parameters'], syms))

    def parse(text):
        expression = sympify(text.replace('^', '**'), locals=names)
        assert not expression.atoms(Float)
        return domain.from_expr(expression)

    def entry(row, column):
        a, b, d = (parse(text) for text in data['matrix'][row][column])
        assert d
        return a/d, b/d

    g = p-m*eta
    T = 4*p+(1-4*m)*eta
    alpha = eta*(16*m*m-1)*g/(16*p*p-1)
    beta = eta*eta*(p-m)*(4*m-1)*g/4
    f, f_imaginary = entry(2, 28)
    a, b = entry(2, 20)
    F, G_real, G_imaginary = alpha*f, beta*a, beta*b
    assert not f_imaginary and F == (T*T-1)/16
    c_plus = (p-m)**2*(4*m+1)*(4*p-1)**2/(512*(4*m-1))
    c_minus = -(p-m)*(p+m)*(4*p+1)**2/512
    for root, value in [((4*p-1)/(4*m-1), c_plus),
                        ((4*p+1)/(4*m-1), c_minus)]:
        substitution = {syms[2]: root.as_expr()}
        assert domain.from_expr(G_real.as_expr().subs(substitution)) == value
        assert domain.from_expr(G_imaginary.as_expr().subs(substitution)) == -value
    w = (T+1)/(4*c_plus)+(1-T)/(4*c_minus)
    v_real = (1-w*(G_real-G_imaginary))/F
    v_imaginary = -w*(G_real+G_imaginary)/F
    # Division by F is exact after clearing base denominators: no T=+/-1
    # locus may be excluded by a hidden denominator.
    for value in [w, v_real, v_imaginary]:
        assert all(degree == 0 for degree in value.denom.degrees()[2:])
    first = alpha*v_real, alpha*v_imaginary
    second = beta*w, beta*w
    assert first[0]*f+second[0]*a-second[1]*b == 1
    assert first[1]*f+second[0]*b+second[1]*a == 0

    def triple(value):
        a, b = value
        if a.denom == b.denom:
            return [str(a.numer), str(b.numer), str(a.denom)]
        return [str(a.numer*b.denom), str(b.numer*a.denom), str(a.denom*b.denom)]

    return dict(parameters=data['parameters'], unit_polynomials=data['unit_polynomials'],
                matrix=[list(row) for row in zip(*data['matrix'])], expected_rank=4,
                max_whole_pivots=1,
                row_combinations=[dict(column=2, expected_entry=['1', '0', '1'],
                    terms=[dict(row=28, coefficient=triple(first)),
                           dict(row=20, coefficient=triple(second))])])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    answer = prepare(json.loads(Path(args.input).read_text()))
    Path(args.output).write_text(json.dumps(answer))
    print('PREPARED_TWO_BRANCH_IDENTITY; full-matrix verification remains required')
