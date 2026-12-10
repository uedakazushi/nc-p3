#!/usr/bin/env python3
"""Certify a unit ideal of external complex polynomials on a rational open set.

Input generators are triples [real numerator, imaginary numerator, denominator]
over Q[parameters]. Only factors of the supplied unit_polynomials may be
cancelled or occur in denominators. Singular computes a lift over Q(i); its
exported coefficients are independently multiplied using rational FLINT pairs.
The conjugate identity is checked too. A certificate therefore holds in both
factors of the quadratic etale algebra after every allowed specialization.

max_power bounds the searched power of the product of allowed units (default1).
UNKNOWN never asserts a common zero. No rank or AS assertion is inferred.
"""
import argparse
import json
from pathlib import Path
import re
import subprocess
import tempfile

from flint import fmpq, fmpq_mpoly, fmpq_mpoly_ctx
import sympy as sp


def certificate(data):
    names = data['parameters']
    assert names and len(names) == len(set(names))
    assert all(re.fullmatch(r'[A-Za-z][A-Za-z0-9_]*', name) for name in names)
    context = fmpq_mpoly_ctx.get(names, ordering='lex')
    one, zero = context.constant(1), context.constant(0)

    def polynomial(text):
        assert isinstance(text, str) and '.' not in text
        return fmpq_mpoly(text.replace('**', '^'), context)

    units = [polynomial(text) for text in data['unit_polynomials']]
    assert units and all(units)
    allowed = []
    product = one
    for value in units:
        product *= value
        coefficient, factors = value.factor()
        reconstructed = context.constant(coefficient)
        for factor, exponent in factors:
            reconstructed *= factor**exponent
            factor /= factor.leading_coefficient()
            if factor not in allowed:
                allowed.append(factor)
        assert reconstructed == value

    def is_unit(value):
        if not value:
            return False
        for factor in allowed:
            while not value.is_constant():
                quotient, remainder = divmod(value, factor)
                if remainder:
                    break
                value = quotient
        return value.is_constant()

    generators = []
    for triple in data['generators']:
        assert len(triple) == 3
        a, b, denominator = map(polynomial, triple)
        assert is_unit(denominator), 'Denominator is not an allowed unit'
        original_a, original_b, cancelled = a, b, one
        if not a and not b:
            continue
        for factor in allowed:
            while True:
                qa, ra = divmod(a, factor)
                qb, rb = divmod(b, factor)
                if ra or rb:
                    break
                a, b = qa, qb
                cancelled *= factor
        coefficient = (a or b).leading_coefficient()
        a, b, cancelled = a/coefficient, b/coefficient, cancelled*coefficient
        assert is_unit(cancelled)
        assert a*cancelled == original_a and b*cancelled == original_b
        if (a, b) not in generators:
            generators.append((a, b))
    assert generators
    maximum = data.get('max_power', 1)
    assert isinstance(maximum, int) and 1 <= maximum <= 4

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
    script += 'ideal original='+','.join('('+singular(a)+')+ci*('+singular(b)+')'
                                        for a, b in generators)+';\n'
    script += 'ideal units='+','.join(singular(u) for u in units)+';\n'
    script += ('ideal J=std(original);poly U,acc,check;U=1;acc=1;int j,n,found;found=0;\n'
               'for(j=1;j<=size(units);j++){U=U*units[j];}\n')
    script += (f'for(n=1;n<={maximum};n++){{'
               'for(j=1;j<=size(units);j++){acc=reduce(acc*units[j],J);}'
               'if(acc==0){found=n;break;}}\n'
               'print("POWER "+string(found));\n'
               'if(found>0){matrix W=lift(original,ideal(U^found));check=0;'
               'for(j=1;j<=nrows(W);j++){check=check+original[j]*W[j,1];'
               'print("WITNESS "+string(j)+" "+string(W[j,1]));}'
               'if(check!=U^found){print("BAD_IDENTITY");}}\nexit;\n')
    with tempfile.TemporaryDirectory(prefix='nc-p3-complex-ideal-') as directory:
        path = Path(directory)/'certificate.sing'
        path.write_text(script)
        run = subprocess.run(['Singular', '-q', str(path)], capture_output=True,
                             text=True, check=True)
    assert '?' not in run.stdout and 'BAD_IDENTITY' not in run.stdout, run.stdout+run.stderr
    powers = [int(line.split()[1]) for line in run.stdout.splitlines() if line.startswith('POWER ')]
    assert len(powers) == 1 and 0 <= powers[0] <= maximum
    power = powers[0]
    result = dict(field='Q(i)', input_generators=len(data['generators']),
                  normalized_generators=len(generators), unit_product_power=power,
                  denominator_and_cancellation_identities='PASS',
                  result='CERTIFIED_UNIT_IDEAL' if power else 'UNKNOWN',
                  limits='Only this ideal on the supplied open set; UNKNOWN is not nonempty.')
    if not power:
        return result
    lines = [line.split(' ', 2) for line in run.stdout.splitlines() if line.startswith('WITNESS ')]
    assert len(lines) == len(generators)
    symbols = sp.symbols(' '.join(variables+['ci']), seq=True)
    local = dict(zip(variables+['ci'], symbols))
    real, imaginary, conjugate_real, conjugate_imaginary = zero, zero, zero, zero
    for j, (_, index, text) in enumerate(lines):
        assert int(index) == j+1
        expression = sp.sympify(text.replace('^', '**'), locals=local)
        assert not expression.atoms(sp.Float)
        coefficients = sp.Poly(expression, *symbols, domain=sp.QQ)
        parts = [{}, {}]
        for exponents, coefficient in coefficients.terms():
            degree = exponents[-1]
            target = parts[degree % 2]
            monomial = exponents[:-1]
            target[monomial] = target.get(monomial, 0)+(-1)**(degree//2)*coefficient
        c, d = [context.from_dict({m: fmpq(str(v)) for m, v in part.items() if v}) for part in parts]
        a, b = generators[j]
        real += a*c-b*d
        imaginary += a*d+b*c
        conjugate_real += a*c-(-b)*(-d)
        conjugate_imaginary += a*(-d)+(-b)*c
    assert real == product**power and not imaginary
    assert conjugate_real == product**power and not conjugate_imaginary
    result['independent_rational_pair_identity'] = 'PASS'
    result['conjugate_identity'] = 'PASS'
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True)
    args = parser.parse_args()
    print(json.dumps(certificate(json.loads(Path(args.input).read_text())), indent=2))
