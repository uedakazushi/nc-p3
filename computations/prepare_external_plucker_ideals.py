#!/usr/bin/env python3
"""Split selected maximal-minor charts into row and column factor ideals.

Input: the external complex matrix convention, parameters, unit_polynomials,
row_sets, column_sets, reference_rows and reference_columns. All index sets
have one common size r. This computes the reference column/row of r-minors
exactly. A candidate common Gaussian factor is computed and every required
division, regular denominator and product identity is checked independently.

Output gives two inputs for verify_external_complex_ideal.py. A mathematical
rank<=r hypothesis is required for the Plucker cross identities on unseen
minors; this tool does NOT assert that hypothesis or full rank. Greatestness
of the candidate common factor is not used in the sufficient criterion.
"""
import argparse
import json
from pathlib import Path
import subprocess
import tempfile

from flint import fmpq_mpoly, fmpq_mpoly_ctx

from verify_external_complex_minors import certificate as minor_certificate


def prepare(data):
    names = data['parameters']
    context = fmpq_mpoly_ctx.get(names, ordering='lex')
    one, zero = context.constant(1), context.constant(0)
    rows, columns = data['row_sets'], data['column_sets']
    reference_rows, reference_columns = data['reference_rows'], data['reference_columns']
    assert reference_rows in rows and reference_columns in columns
    size = len(reference_rows)
    assert size and all(len(s) == size for s in rows+columns)
    assert len({tuple(s) for s in rows}) == len(rows)
    assert len({tuple(s) for s in columns}) == len(columns)
    source = {key: data[key] for key in ['parameters', 'unit_polynomials', 'matrix']}
    row_minors = minor_certificate(source | dict(factor_norms=False,
        selections=[dict(rows=s, columns=reference_columns) for s in rows]))['selected_minors']
    column_minors = minor_certificate(source | dict(factor_norms=False,
        selections=[dict(rows=reference_rows, columns=s) for s in columns]))['selected_minors']

    def polynomial(text):
        assert isinstance(text, str) and '.' not in text
        return fmpq_mpoly(text.replace('**', '^'), context)

    allowed = []
    for text in data['unit_polynomials']:
        value = polynomial(text)
        assert value
        coefficient, factors = value.factor()
        check = context.constant(coefficient)
        for factor, exponent in factors:
            check *= factor**exponent
            factor /= factor.leading_coefficient()
            if factor not in allowed:
                allowed.append(factor)
        assert check == value

    def unit(value):
        if not value:
            return False
        for factor in allowed:
            while not value.is_constant():
                quotient, remainder = divmod(value, factor)
                if remainder:
                    break
                value = quotient
        return value.is_constant()

    def primitive(record):
        a, b, scale = map(polynomial, record['determinant_parts'])
        a, b = a*scale, b*scale
        original_a, original_b, cancelled = a, b, one
        denominator = one
        for text in record['clearing_denominators']:
            denominator *= polynomial(text)
        assert unit(denominator)
        if a or b:
            for factor in allowed:
                while True:
                    qa, ra = divmod(a, factor)
                    qb, rb = divmod(b, factor)
                    if ra or rb:
                        break
                    a, b, cancelled = qa, qb, cancelled*factor
            coefficient = (a or b).leading_coefficient()
            a, b, cancelled = a/coefficient, b/coefficient, cancelled*coefficient
        assert unit(cancelled)
        assert a*cancelled == original_a and b*cancelled == original_b
        return (a, b), [str(cancelled), str(denominator)]

    row_data = [primitive(record) for record in row_minors]
    column_data = [primitive(record) for record in column_minors]
    row_polynomials = [pair for pair, multiplier in row_data]
    reference_index = rows.index(reference_rows)
    assert any(row_polynomials[reference_index])
    assert row_polynomials[reference_index] == column_data[columns.index(reference_columns)][0]

    def singular(value):
        terms = []
        for powers, coefficient in value.to_dict().items():
            term = '('+str(coefficient)+')'
            for j, exponent in enumerate(powers):
                if exponent:
                    term += f'*v{j}^{exponent}'
            terms.append(term)
        return '+'.join(terms) or '0'

    variables = [f'v{j}' for j in range(len(names))]
    script = 'ring r=(0,ci),('+','.join(reversed(variables))+'),dp;minpoly=ci^2+1;short=0;\n'
    script += 'ideal q='+','.join('('+singular(a)+')+ci*('+singular(b)+')'
                                 for a, b in row_polynomials)+';\n'
    script += 'poly D=0;int j;for(j=1;j<=size(q);j++){D=gcd(D,q[j]);}\nprint("FACTOR "+string(D));exit;\n'
    with tempfile.TemporaryDirectory(prefix='nc-p3-plucker-') as directory:
        path = Path(directory)/'factor.sing'
        path.write_text(script)
        run = subprocess.run(['Singular', '-q', str(path)], capture_output=True, text=True, check=True)
    assert '?' not in run.stdout, run.stdout+run.stderr
    lines = [line[7:] for line in run.stdout.splitlines() if line.startswith('FACTOR ')]
    assert len(lines) == 1 and '.' not in lines[0]
    extension = fmpq_mpoly_ctx.get(variables+['ci'], ordering='lex')
    parts = [{}, {}]
    for exponents, coefficient in fmpq_mpoly(lines[0], extension).to_dict().items():
        degree, key = int(exponents[-1]), exponents[:-1]
        target = parts[degree % 2]
        target[key] = target.get(key, 0)+(-1)**(degree//2)*coefficient
    A, B = [context.from_dict({k: v for k, v in part.items() if v}) for part in parts]
    norm = A*A+B*B
    assert norm
    row_factors = []
    for a, b in row_polynomials:
        c, ra = divmod(a*A+b*B, norm)
        d, rb = divmod(b*A-a*B, norm)
        assert not ra and not rb
        assert c*A-d*B == a and c*B+d*A == b
        row_factors.append((c, d))
    C, E = row_factors[reference_index]
    reference_norm = C*C+E*E
    assert reference_norm
    column_factors = []
    for (a, b), multiplier in column_data:
        c, d, denominator = a*C+b*E, b*C-a*E, reference_norm
        common = c.gcd(d).gcd(denominator)
        c, d, denominator = c/common, d/common, denominator/common
        coefficient = denominator.leading_coefficient()
        c, d, denominator = c/coefficient, d/coefficient, denominator/coefficient
        assert unit(denominator), 'Column factor has a nonunit pole'
        assert c*C-d*E == a*denominator and c*E+d*C == b*denominator
        column_factors.append([str(c), str(d), str(denominator)])
    base = {key: data[key] for key in ['parameters', 'unit_polynomials']}
    return dict(row_ideal_input=base | dict(generators=[[str(a), str(b), '1'] for a, b in row_factors]),
                column_ideal_input=base | dict(generators=column_factors),
                common_factor=[str(A), str(B)], row_sets=rows, column_sets=columns,
                reference_rows=reference_rows, reference_columns=reference_columns,
                row_multipliers=[multiplier for pair, multiplier in row_data],
                column_multipliers=[multiplier for pair, multiplier in column_data],
                exact_factor_and_multiplier_identities='PASS',
                limits=f'Rank<={size} and unit-ideal certificates remain required; no AS assertion.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    answer = prepare(json.loads(Path(args.input).read_text()))
    Path(args.output).write_text(json.dumps(answer))
    print('PREPARED_VERIFIED_PLUCKER_FACTORS', len(answer['row_sets']), len(answer['column_sets']))
