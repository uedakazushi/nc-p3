#!/usr/bin/env python3
"""Compare exact complex minors with independent symbolic determinants."""
import random

from flint import fmpq_mpoly, fmpq_mpoly_ctx
import sympy as sp

from verify_external_complex_minors import certificate, determinant_parts


def check():
    rng = random.Random(22)
    context = fmpq_mpoly_ctx.get(['x', 'y'], ordering='lex')
    x, y = sp.symbols('x y', real=True)
    count = 0
    for n in range(1, 5):
        for test in range(8):
            raw = [[sp.expand(sum((rng.randrange(-2, 3)+sp.I*rng.randrange(-2, 3))*t
                                 for t in [1, x, y, x*y])) for _ in range(n)] for _ in range(n)]
            if test == 0:
                raw[0] = [sp.Integer(0)]*n
            if test == 1 and n > 1:
                raw[-1] = raw[0][:]
            if test == 2:
                raw[0] = [sp.expand(v*(x+y)) for v in raw[0]]
            matrix = [[(fmpq_mpoly(str(sp.re(v)).replace('**', '^'), context),
                        fmpq_mpoly(str(sp.im(v)).replace('**', '^'), context)) for v in row] for row in raw]
            a, b, scale = determinant_parts(matrix, context)
            actual = sp.sympify(str(a*scale).replace('^', '**'), locals={'x': x, 'y': y})
            actual += sp.I*sp.sympify(str(b*scale).replace('^', '**'), locals={'x': x, 'y': y})
            expected = sp.Matrix(raw).det(method='berkowitz')
            assert sp.expand(actual-expected) == 0
            count += 1
    common = dict(parameters=['x'], unit_polynomials=['1'], selections=[dict(rows=[0], columns=[0])])
    norm = common | dict(matrix=[[['x', '1', '1']]])
    record = certificate(norm)['selected_minors'][0]
    assert not record['zero'] and record['nonunit_norm_factors'] == [dict(polynomial='x^2 + 1', exponent=1)]
    unfactored = certificate(norm | dict(factor_norms=False))['selected_minors'][0]
    assert unfactored['determinant_parts'] == record['determinant_parts']
    assert unfactored['nonunit_norm_factors'] is None
    assert unfactored['factor_product_identities'] == 'NOT_REQUESTED'
    assert not certificate(norm | {'unit_polynomials': ['x^2+1']})['selected_minors'][0]['nonunit_norm_factors']
    content = common | dict(matrix=[[['x', '0', '1'], ['0', '0', '1']],
                                    [['0', '0', '1'], ['x', '0', '1']]],
                            selections=[dict(rows=[0, 1], columns=[0, 1])])
    record = certificate(content)['selected_minors'][0]
    assert record['nonunit_norm_factors'] == [dict(polynomial='x', exponent=4)]
    rational = common | dict(matrix=[[['1', '1', 'x']]], unit_polynomials=['x'])
    record = certificate(rational)['selected_minors'][0]
    assert not record['zero'] and not record['nonunit_norm_factors']
    zero = common | dict(matrix=[[['0', '0', '1']]])
    assert certificate(zero)['selected_minors'][0]['zero']
    for denominator in ['x', '0']:
        try:
            certificate(common | dict(matrix=[[['0', '0', denominator]]]))
        except AssertionError:
            pass
        else:
            raise AssertionError('A forbidden denominator was accepted')
    point = {x: sp.I, y: -sp.I}
    assert (x*x+1).subs(point) == (y*y+1).subs(point) == 0
    assert ((x+y)**2+4).subs(point) == 4
    realification = sp.Matrix([[x, y, -1, -1], [1, 1, x, y]])
    assert realification.subs(point).rank() == 2
    return f'PASS: {count} independent polynomial determinants, retained nonunit content, exact norms, denominator boundaries and mixed conjugate charts.'


if __name__ == '__main__':
    print(check())
