#!/usr/bin/env python3
"""Compare chain certificates with exact direct certificates on small ideals."""
from copy import deepcopy

from verify_external_complex_ideal import certificate as direct
from verify_external_complex_ideal_chain import certificate

examples = [
    dict(parameters=['x', 'y'], unit_polynomials=['x'],
         generators=[['x^2', '0', '1']]),
    dict(parameters=['x', 'y'], unit_polynomials=['x'],
         generators=[['x^2', '0', '1']], max_power=2),
    dict(parameters=['x', 'y'], unit_polynomials=['1'],
         generators=[['x^2', '0', '1']], complex_target=['x', '0']),
    dict(parameters=['x', 'y'], unit_polynomials=['1'],
         generators=[['x^2', '0', '1']], complex_target=['x', '0'], target_power=2),
    dict(parameters=['x', 'y'], unit_polynomials=['1'],
         generators=[['x', '1', '1'], ['y', '-1', '1']],
         complex_target=['x*y+1', 'y-x']),
    dict(parameters=['x', 'y'], unit_polynomials=['1'],
         generators=[['x', '1', '1'], ['x', '-1', '1']]),
]
for example in examples:
    expected = direct(example)
    actual = certificate(example)
    assert actual['result'] == expected['result']
    assert actual['unit_product_power'] == expected['unit_product_power']
    assert actual['independent_basis_membership'] == 'PASS'
    assert actual['independent_division_chain'] == 'PASS'
    assert actual['conjugate_identity'] == 'PASS'
    assert actual['target_factorization_identity'] == 'PASS'

for text in ['y', '0', '1.0']:
    bad = deepcopy(examples[0])
    bad['generators'][0][2] = text
    try:
        certificate(bad)
        raise RuntimeError('Invalid denominator accepted')
    except AssertionError:
        pass
try:
    certificate(examples[0] | dict(include_witness=True))
    raise RuntimeError('Unsupported expanded witness accepted')
except AssertionError:
    pass
print('PASS: direct/chain agreement, unit and target powers, complex factor product, conjugates, proper ideals and invalid inputs.')
