#!/usr/bin/env python3
"""Certify localized complex ideal membership by a basis and division chain.

Uses the direct complex-ideal input convention, excluding include_witness.
A candidate basis is lifted only once; the target is factored with its exact
product verified. Each basis membership, each successive multiplication by an
allowed unit or target factor, and each division remainder is independently
checked over rational FLINT pairs, including coefficient conjugates. Division
is performed explicitly in the matching monomial order. No final
large expanded lift is required. Completeness of the basis is not trusted or
needed for a successful certificate. UNKNOWN is never a nonemptiness claim.
"""
import argparse
import json
from pathlib import Path
import re
import subprocess
import tempfile
from flint import fmpq_mpoly, fmpq_mpoly_ctx

def certificate(data):
    names = data['parameters']
    assert names and len(names) == len(set(names))
    assert all((re.fullmatch('[A-Za-z][A-Za-z0-9_]*', name) for name in names))
    context = fmpq_mpoly_ctx.get(names, ordering='lex')
    one, zero = (context.constant(1), context.constant(0))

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
            reconstructed *= factor ** exponent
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
    include_witness = data.get('include_witness', False)
    assert not include_witness, 'Use the direct verifier for an expanded witness'
    assert isinstance(include_witness, bool)
    generators, normalizations = ([], [])
    for input_index, triple in enumerate(data['generators']):
        assert len(triple) == 3
        a, b, denominator = map(polynomial, triple)
        assert is_unit(denominator), 'Denominator is not an allowed unit'
        original_a, original_b, cancelled = (a, b, one)
        if not a and (not b):
            continue
        for factor in allowed:
            while True:
                qa, ra = divmod(a, factor)
                qb, rb = divmod(b, factor)
                if ra or rb:
                    break
                a, b = (qa, qb)
                cancelled *= factor
        coefficient = (a or b).leading_coefficient()
        a, b, cancelled = (a / coefficient, b / coefficient, cancelled * coefficient)
        assert is_unit(cancelled)
        assert a * cancelled == original_a and b * cancelled == original_b
        if (a, b) not in generators:
            generators.append((a, b))
        normalizations.append(dict(input_index=input_index, generator_index=generators.index((a, b)), cancelled_factor=str(cancelled), denominator=str(denominator)))
    assert generators
    maximum = data.get('max_power', 1)
    assert isinstance(maximum, int) and 1 <= maximum <= 4
    has_target = 'complex_target' in data
    target_parts = data.get('complex_target', ['1', '0'])
    assert len(target_parts) == 2
    target_real, target_imaginary = map(polynomial, target_parts)
    assert target_real or target_imaginary
    target_power = data.get('target_power', 1)
    assert isinstance(target_power, int) and 1 <= target_power <= 4
    expected_real, expected_imaginary = (one, zero)
    for _ in range(target_power):
        expected_real, expected_imaginary = (expected_real * target_real - expected_imaginary * target_imaginary, expected_real * target_imaginary + expected_imaginary * target_real)

    def singular(value):
        terms = []
        for powers, coefficient in value.to_dict().items():
            term = '(' + str(coefficient) + ')'
            for j, exponent in enumerate(powers):
                if exponent:
                    term += f'*v{j}^{exponent}'
            terms.append(term)
        return '+'.join(terms) or '0'
    variables = [f'v{j}' for j in range(len(names))]
    script = 'ring r=(0,ci),(' + ','.join(reversed(variables)) + '),dp;minpoly=ci^2+1;short=0;\n'
    script += 'ideal original=' + ','.join(('(' + singular(a) + ')+ci*(' + singular(b) + ')' for a, b in generators)) + ';\n'
    script += 'ideal units=' + ','.join((singular(u) for u in units)) + ';\n'
    script += 'poly target=(' + singular(target_real) + ')+ci*(' + singular(target_imaginary) + ');\n'
    script += 'matrix T;ideal J=liftstd(original,T);int j,k,n,found;found=0;\n'
    script += 'print("BASIS_COUNT "+string(size(J)));for(j=1;j<=size(J);j++){print("BASIS "+string(j)+" "+string(J[j]));for(k=1;k<=nrows(T);k++){print("B "+string(k)+" "+string(j)+" "+string(T[k,j]));}}\n'
    script += 'list F=factorize(target);for(j=1;j<=size(F[1]);j++){print("FACTOR "+string(F[2][j])+" "+string(F[1][j]));}exit;\n'
    with tempfile.TemporaryDirectory(prefix='nc-p3-complex-chain-') as directory:
        path = Path(directory) / 'certificate.sing'
        path.write_text(script)
        run = subprocess.run(['Singular', '-q', str(path)], capture_output=True, text=True, check=True)
    assert '?' not in run.stdout and 'BAD_UNIT' not in run.stdout, run.stdout + run.stderr
    witness_context = fmpq_mpoly_ctx.get(variables + ['ci'], ordering='lex')

    def pair(text):
        assert '.' not in text
        parts = [{}, {}]
        for exponents, coefficient in fmpq_mpoly(text, witness_context).to_dict().items():
            degree, key = (int(exponents[-1]), exponents[:-1])
            part = parts[degree % 2]
            part[key] = part.get(key, 0) + (-1) ** (degree // 2) * coefficient
        return tuple((context.from_dict({m: v for m, v in part.items() if v}) for part in parts))

    def add(x, y):
        return (x[0] + y[0], x[1] + y[1])

    def multiply(x, y):
        return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])

    def conjugate(x):
        return (x[0], -x[1])

    def weighted(values, coefficients):
        answer = (zero, zero)
        for value, coefficient in zip(values, coefficients):
            answer = add(answer, multiply(value, coefficient))
        return answer
    lines = run.stdout.splitlines()
    counts = [int(line.split()[1]) for line in lines if line.startswith('BASIS_COUNT ')]
    assert len(counts) == 1 and counts[0] > 0
    basis = {}
    coefficients = {}
    factors = []
    for line in lines:
        if line.startswith('BASIS '):
            _, j, t = line.split(' ', 2)
            j = int(j) - 1
            assert j not in basis
            basis[j] = pair(t)
        elif line.startswith('B '):
            _, j, k, t = line.split(' ', 3)
            key = (int(j) - 1, int(k) - 1)
            assert key not in coefficients
            coefficients[key] = pair(t)
        elif line.startswith('FACTOR '):
            _, exponent, t = line.split(' ', 2)
            exponent = int(exponent)
            assert exponent > 0
            factors.extend([pair(t)] * exponent)
    count = counts[0]
    assert set(basis) == set(range(count))
    assert set(coefficients) == {(j, k) for j in range(len(generators)) for k in range(count)}
    for k in range(count):
        weights = [coefficients[j, k] for j in range(len(generators))]
        assert weighted(generators, weights) == basis[k]
        assert weighted(list(map(conjugate, generators)), list(map(conjugate, weights))) == conjugate(basis[k])
    basis = [basis[k] for k in range(count)]
    reconstructed = (one, zero)
    for factor in factors:
        reconstructed = multiply(reconstructed, factor)
    assert factors and reconstructed == (target_real, target_imaginary)

    def order(exponents):
        return (sum(exponents), tuple((-n for n in exponents)))

    def lead(value):
        a, b = (value[0].to_dict(), value[1].to_dict())
        exponent = max(set(a) | set(b), key=order)
        return (exponent, (a.get(exponent, 0), b.get(exponent, 0)))
    leads = [lead(value) for value in basis]

    def divide(source):
        work = source
        remainder = (zero, zero)
        quotients = [(zero, zero) for value in basis]
        while work != (zero, zero):
            exponent, coefficient = lead(work)
            for j, (divisor_exponent, divisor_coefficient) in enumerate(leads):
                if all((a >= b for a, b in zip(exponent, divisor_exponent))):
                    powers = tuple((a - b for a, b in zip(exponent, divisor_exponent)))
                    c, d = coefficient
                    u, v = divisor_coefficient
                    norm = u * u + v * v
                    monomial = (context.from_dict({powers: (c * u + d * v) / norm}), context.from_dict({powers: (d * u - c * v) / norm}))
                    product = multiply(monomial, basis[j])
                    work = (work[0] - product[0], work[1] - product[1])
                    quotients[j] = add(quotients[j], monomial)
                    break
            else:
                term = tuple((context.from_dict({exponent: c}) for c in coefficient))
                remainder = add(remainder, term)
                work = (work[0] - term[0], work[1] - term[1])
        assert source == add(weighted(basis, quotients), remainder)
        assert conjugate(source) == add(weighted(list(map(conjugate, basis)), list(map(conjugate, quotients))), conjugate(remainder))
        return remainder
    current = (one, zero)
    power = 0
    divisions = 0
    for n in range(1, maximum + 1):
        multipliers = [(unit, zero) for unit in units]
        if n == 1:
            multipliers += factors * target_power
        for multiplier in multipliers:
            current = divide(multiply(current, multiplier))
            divisions += 1
        if current == (zero, zero):
            power = n
            break
    result = dict(field='Q(i)', input_generators=len(data['generators']), normalized_generators=len(generators), basis_generators=count, verified_divisions=divisions, target_factors=len(factors), target_factorization_identity='PASS', unit_product_power=power, denominator_and_cancellation_identities='PASS', independent_basis_membership='PASS', independent_division_chain='PASS', conjugate_identity='PASS', result=('CERTIFIED_TARGET_MEMBERSHIP' if has_target else 'CERTIFIED_UNIT_IDEAL') if power else 'UNKNOWN', limits='Only the supplied localized ideal and target; no completeness of the candidate basis or AS assertion is needed or inferred.')
    if has_target:
        result.update(target_power=target_power, complex_target=[str(target_real), str(target_imaginary)])
    return result
if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True)
    args = parser.parse_args()
    print(json.dumps(certificate(json.loads(Path(args.input).read_text())), indent=2))
