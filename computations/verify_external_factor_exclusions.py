#!/usr/bin/env python3
"""Certify incompatible polynomial factors on an externally specified open set.

Input: independent parameters, polynomial factors, allowed unit_polynomials,
pairs of factor indices, and optional max_power (default1). If a positive
power of the product of allowed units belongs to a pair ideal, their common
zero set misses the allowed open set. Every successful membership is checked
again as a polynomial identity using explicit lift coefficients over Q.
Failure within the given power bound is UNKNOWN, not a nonemptiness result.
No external mathematical coefficients or private tables are stored here.
"""
import argparse
import json
from pathlib import Path
import subprocess
import tempfile

import sympy as sp


def verify(data):
    names = data['parameters']
    assert names and len(names) == len(set(names))
    parameters = tuple(sp.Symbol(name) for name in names)
    ring = sp.QQ.poly_ring(*parameters)

    def polynomial(value):
        expression = sp.sympify(value.replace('^', '**'), locals=dict(zip(names, parameters)))
        assert not expression.has(sp.Float)
        return ring.from_sympy(expression)

    factors = [polynomial(value) for value in data['factors']]
    units = [polynomial(value) for value in data['unit_polynomials']]
    assert all(factors) and units and all(units)
    pairs = data['pairs']
    assert all(len(pair) == 2 and len(set(pair)) == 2
               and all(isinstance(i, int) and 0 <= i < len(factors) for i in pair)
               for pair in pairs)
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
    script += ('poly U=1;int j,n,found;poly acc;ideal original,J;matrix witness;\n'
               'for(j=1;j<=size(units);j++){U=U*units[j];}\n')
    for k, (a, b) in enumerate(pairs):
        script += f'original=ideal({singular(factors[a])},{singular(factors[b])});\n'
        script += 'J=std(original);acc=1;found=0;\n'
        script += (f'for(n=1;n<={max_power};n++){{'
                   'for(j=1;j<=size(units);j++){acc=reduce(acc*units[j],J);if(acc==0){break;}}'
                   'if(acc==0){found=n;break;}}\n'
                   'if(found>0){witness=lift(original,ideal(U^found));'
                   'if(U^found-original[1]*witness[1,1]-original[2]*witness[2,1]!=0)'
                   '{print("BAD_IDENTITY");exit;}}\n')
        script += f'print("PAIR {k} POWER "+string(found));\n'
    script += 'exit;\n'
    with tempfile.TemporaryDirectory(prefix='nc-p3-factor-exclusions-') as directory:
        path = Path(directory)/'certificate.sing'
        path.write_text(script)
        result = subprocess.run(['Singular', '-q', str(path)], capture_output=True,
                                text=True, check=True)
    assert '?' not in result.stdout and 'BAD_IDENTITY' not in result.stdout, result.stdout+result.stderr
    lines = [line.split() for line in result.stdout.splitlines() if line.startswith('PAIR ')]
    assert len(lines) == len(pairs)
    records = []
    for k, line in enumerate(lines):
        assert line[:3] == ['PAIR', str(k), 'POWER']
        power = int(line[3])
        records.append({'pair': pairs[k], 'unit_product_power': power,
                        'result': 'CERTIFIED_EXCLUSION' if power else 'UNKNOWN'})
    return {'field': 'Q', 'pairs': records,
            'explicit_membership_identities': 'PASS',
            'limits': 'UNKNOWN is not nonempty; no full covering or AS assertion is inferred.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True)
    args = parser.parse_args()
    print(json.dumps(verify(json.loads(Path(args.input).read_text())), indent=2))
