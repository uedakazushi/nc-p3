#!/usr/bin/env python3
"""Certify incompatible polynomial factors on an externally specified open set.

Input: independent parameters, polynomial factors, allowed unit_polynomials,
pairs of factor indices, and optional max_power (default1). If a positive
power of the product of allowed units belongs to a pair ideal, their common
zero set misses the allowed open set. Every successful membership is checked
again as a polynomial identity using explicit lift coefficients over Q.
Failure within the given power bound is UNKNOWN, not a nonemptiness result.
Alternatively, `ideals` is a list of polynomial-generator lists, replacing
factors and pairs. This reuses exact exported minors without recomputing them.
Optional `native_polynomials` parses rational polynomials directly with FLINT.
With `product_generators`, factor the supplied polynomials exactly and test all
minimal factor transversals. This proves a cover only if every transversal is
excluded. Zero generators, powers and repeated factors are handled exactly.
No external mathematical coefficients or private tables are stored here.
"""
import argparse
import json
from pathlib import Path
import subprocess
import tempfile

import sympy as sp


def factor_cover(data):
    from flint import fmpq_mpoly, fmpq_mpoly_ctx
    assert not any(key in data for key in ('ideals', 'factors', 'pairs'))
    names = data['parameters']
    assert names and len(names) == len(set(names))
    context = fmpq_mpoly_ctx.get(names, ordering='lex')
    factors, supports, zero_count = [], [], 0
    for text in data['product_generators']:
        assert isinstance(text, str) and '.' not in text
        polynomial = fmpq_mpoly(text.replace('**', '^'), context)
        if not polynomial:
            zero_count += 1
            continue
        coefficient, decomposition = polynomial.factor()
        reconstructed, support = context.constant(coefficient), set()
        for factor, exponent in decomposition:
            reconstructed *= factor**exponent
            factor = factor / factor.leading_coefficient()
            if factor not in factors:
                factors.append(factor)
            support.add(factors.index(factor))
        assert reconstructed == polynomial
        supports.append(frozenset(support))
    assert supports, 'All supplied generators vanish identically'
    bound = data.get('max_transversals', 4096)
    assert isinstance(bound, int) and 1 <= bound <= 10000
    transversals = [frozenset()]
    for support in supports:
        candidates = set()
        for subset in transversals:
            if subset & support:
                candidates.add(subset)
            else:
                candidates.update(subset | {factor} for factor in support)
        transversals = []
        for subset in sorted(candidates, key=lambda v: (len(v), tuple(sorted(v)))):
            if not any(previous <= subset for previous in transversals):
                transversals.append(subset)
        assert len(transversals) <= bound, 'Transversal budget exceeded; no cover asserted'
    for subset in transversals:
        assert all(subset & support for support in supports)
        assert all(any(not ((subset - {factor}) & support) for support in supports)
                   for factor in subset)
    reduced = {key: value for key, value in data.items() if key != 'product_generators'}
    reduced['ideals'] = [[str(factors[i]) for i in sorted(subset)] for subset in transversals]
    reduced['native_polynomials'] = True
    result = verify(reduced) if transversals else {'ideals': [],
        'explicit_membership_identities': 'PASS_CONSTANT_GENERATOR'}
    return {'field': 'Q', 'nonzero_generators': len(supports), 'zero_generators': zero_count,
            'factor_count': len(factors), 'factor_product_identities': 'PASS',
            'supports': [sorted(v) for v in supports],
            'minimal_transversals': [sorted(v) for v in transversals],
            'exclusions': result,
            'result': ('CERTIFIED_COVER' if all(r['result'] == 'CERTIFIED_EXCLUSION'
                        for r in result['ideals']) else 'UNKNOWN'),
            'limits': 'A cover concerns only the supplied polynomial ideal and allowed open set.'}


def verify(data):
    if 'product_generators' in data:
        return factor_cover(data)
    names = data['parameters']
    assert names and len(names) == len(set(names))
    parameters = tuple(sp.Symbol(name) for name in names)
    ring = sp.QQ.poly_ring(*parameters)
    native = data.get('native_polynomials', False)
    if native:
        from flint import fmpq_mpoly, fmpq_mpoly_ctx
        context = fmpq_mpoly_ctx.get(names, ordering='lex')

    def polynomial(value):
        if native:
            assert isinstance(value, str) and '.' not in value
            return ring.ring.from_dict(fmpq_mpoly(value.replace('**', '^'), context).to_dict())
        expression = sp.sympify(value.replace('^', '**'), locals=dict(zip(names, parameters)))
        assert not expression.has(sp.Float)
        return ring.from_sympy(expression)

    units = [polynomial(value) for value in data['unit_polynomials']]
    assert units and all(units)
    if 'ideals' in data:
        assert 'factors' not in data and 'pairs' not in data
        ideals = [[polynomial(value) for value in generators] for generators in data['ideals']]
        assert ideals and all(generators and any(generators) for generators in ideals)
        pairs, prefix = None, 'IDEAL'
    else:
        factors = [polynomial(value) for value in data['factors']]
        assert all(factors)
        pairs, prefix = data['pairs'], 'PAIR'
        assert all(len(pair) == 2 and len(set(pair)) == 2
                   and all(isinstance(i, int) and 0 <= i < len(factors) for i in pair)
                   for pair in pairs)
        ideals = [[factors[a], factors[b]] for a, b in pairs]
    max_power = data.get('max_power', 1)
    assert isinstance(max_power, int) and 1 <= max_power <= 4

    def singular(value):
        terms = []
        for powers, coefficient in value.items():
            term = '('+str(coefficient)+')'
            for j, exponent in enumerate(powers):
                if exponent:
                    term += f'*v{j}^{exponent}'
            terms.append(term)
        return '+'.join(terms) or '0'

    script = 'ring r=0,('+','.join(f'v{j}' for j in reversed(range(len(parameters))))+'),dp;\n'
    script += 'ideal units='+','.join(singular(value) for value in units)+';\n'
    script += ('poly U=1;int j,n,found;poly acc,reconstructed;ideal original,J;matrix witness;\n'
               'for(j=1;j<=size(units);j++){U=U*units[j];}\n')
    for k, generators in enumerate(ideals):
        script += 'original=ideal('+','.join(singular(value) for value in generators)+');\n'
        script += 'J=std(original);acc=1;found=0;\n'
        script += (f'for(n=1;n<={max_power};n++){{'
                   'for(j=1;j<=size(units);j++){acc=reduce(acc*units[j],J);if(acc==0){break;}}'
                   'if(acc==0){found=n;break;}}\n'
                   'if(found>0){witness=lift(original,ideal(U^found));reconstructed=0;'
                   'for(j=1;j<=nrows(witness);j++){reconstructed=reconstructed+original[j]*witness[j,1];}'
                   'if(U^found-reconstructed!=0)'
                   '{print("BAD_IDENTITY");exit;}}\n')
        script += f'print("{prefix} {k} POWER "+string(found));\n'
    script += 'exit;\n'
    with tempfile.TemporaryDirectory(prefix='nc-p3-factor-exclusions-') as directory:
        path = Path(directory)/'certificate.sing'
        path.write_text(script)
        result = subprocess.run(['Singular', '-q', str(path)], capture_output=True,
                                text=True, check=True)
    assert '?' not in result.stdout and 'BAD_IDENTITY' not in result.stdout, result.stdout+result.stderr
    lines = [line.split() for line in result.stdout.splitlines() if line.startswith(prefix+' ')]
    assert len(lines) == len(ideals)
    records = []
    for k, line in enumerate(lines):
        assert line[:3] == [prefix, str(k), 'POWER']
        power = int(line[3])
        record = {'pair': pairs[k]} if pairs is not None else {'ideal': k, 'generator_count': len(ideals[k])}
        records.append(record | {'unit_product_power': power,
                                 'result': 'CERTIFIED_EXCLUSION' if power else 'UNKNOWN'})
    return {'field': 'Q', 'pairs' if pairs is not None else 'ideals': records,
            'explicit_membership_identities': 'PASS',
            'limits': 'UNKNOWN is not nonempty; no full covering or AS assertion is inferred.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True)
    args = parser.parse_args()
    print(json.dumps(verify(json.loads(Path(args.input).read_text())), indent=2))
