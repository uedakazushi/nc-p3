#!/usr/bin/env python3
"""Check localized elementary reductions, including preserved excluded zeros."""
from copy import deepcopy

from prepare_external_localized_ideal import prepare
from verify_external_complex_ideal import certificate


data = dict(parameters=['x', 'y'], unit_polynomials=['x'],
            generators=[['y^2+x', '0', '1'], ['y^2+2*x', '0', '1']])
answer = prepare(data)
assert answer['steps'] and answer['localized_ideal_equalities'] == 'PASS'
assert certificate(answer['output'])['result'] == 'CERTIFIED_UNIT_IDEAL'
assert certificate(data)['result'] == 'CERTIFIED_UNIT_IDEAL'

proper = data | dict(unit_polynomials=['1'])
answer = prepare(proper)
assert certificate(answer['output'])['result'] == 'UNKNOWN'
assert certificate(proper)['result'] == 'UNKNOWN'

complex_data = dict(parameters=['x', 'y'], unit_polynomials=['1'],
                    generators=[['x', 'y', '1'], ['-y', 'x', '1']],
                    complex_target=['x', 'y'])
answer = prepare(complex_data)
assert len(answer['output']['generators']) == 1
assert answer['output']['complex_target'] == ['x', 'y']
assert certificate(answer['output'])['result'] == 'CERTIFIED_TARGET_MEMBERSHIP'

for key, value in [('max_sweeps', 0), ('max_sweeps', 9)]:
    try:
        prepare(data | {key: value})
        raise RuntimeError('Invalid sweep count accepted')
    except AssertionError:
        pass
for bad_denominator in ['y', '0', '1.0']:
    bad = deepcopy(data)
    bad['generators'][0][2] = bad_denominator
    try:
        prepare(bad)
        raise RuntimeError('Invalid denominator accepted')
    except AssertionError:
        pass

print('PASS: localized elementary identities, retained nonunit zeros, Gaussian duplicates, target transport and invalid inputs.')
