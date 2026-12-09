#!/usr/bin/env python3
"""Exact diagonal orbit limit from external tensors, with all-domain units.

JSON: symbols, tensor, target_tensor (256 entries each), four integer weights,
and unit_polynomials defining the allowed coefficient domain. The common
diagonal change in all four slots is divided by t**sum(weights). No source
table is included. AS regularity and component conclusions are separate.
"""

import argparse
import itertools
import json
from pathlib import Path

import sympy as sp


def verify(data):
    symbols = tuple(sp.Symbol(name) for name in data['symbols'])
    assert symbols
    local = {str(x): x for x in symbols} | {'I': sp.I}

    def parse(value):
        value = sp.cancel(sp.sympify(value, locals=local))
        assert value.free_symbols <= set(symbols) and not value.has(sp.Float)
        return value

    units = [sp.Poly(parse(v), *symbols, domain=sp.QQ_I) for v in data['unit_polynomials']]
    assert all(not p.is_zero for p in units)

    def localized_unit(value):
        p = sp.Poly(value, *symbols, domain=sp.QQ_I)
        if p.is_zero:
            return False
        for unit in units:
            while True:
                common = p.gcd(unit)
                if common.total_degree() == 0:
                    break
                p = p.exquo(common)
        return p.total_degree() == 0

    source, target = [list(map(parse, data[name])) for name in ('tensor', 'target_tensor')]
    assert len(source) == len(target) == 256
    assert all(localized_unit(sp.fraction(v)[1]) for v in source + target)
    assert any(v and not v.free_symbols for v in target), "Need a constant nonzero target coefficient"
    weights = data['weights']
    assert len(weights) == 4 and all(isinstance(v, int) for v in weights)
    excesses = set()
    for word, value, limit in zip(itertools.product(range(4), repeat=4), source, target):
        excess = sum(weights[j] for j in word) - sum(weights)
        if value:
            assert excess >= 0
            excesses.add(excess)
        assert sp.cancel((value if excess == 0 else 0) - limit) == 0
    return {'result': 'PASS', 'coefficient_field': 'Q(i) in the listed symbols',
            'weights': weights, 'nonzero_term_excesses': sorted(excesses),
            'all_denominators_are_localized_units': True,
            'limit_is_nonzero_at_all_permitted_values': True,
            'scope': 'Exact projective orbit limit. All-degree AS and component membership require the stated proof.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    args = parser.parse_args()
    print(json.dumps(verify(json.loads(args.input.read_text())), indent=2))
