#!/usr/bin/env python3
"""Exact checks distinguishing complex ideals from their real and imaginary parts."""
from verify_external_complex_ideal import certificate


def check():
    common = dict(parameters=['x'], unit_polynomials=['1'])
    # The individual norms share both roots, but the complex generators have
    # no common zero. Splitting real and imaginary parts would give the wrong
    # answer for the single-generator case immediately below.
    result = certificate(common | dict(generators=[['x', '1', '1'], ['x', '-1', '1']]))
    assert result['result'] == 'CERTIFIED_UNIT_IDEAL'
    assert result['independent_rational_pair_identity'] == 'PASS'
    assert result['conjugate_identity'] == 'PASS'
    assert certificate(common | dict(generators=[['x', '1', '1']]))['result'] == 'UNKNOWN'
    for maximum, expected in [(1, 'UNKNOWN'), (4, 'CERTIFIED_UNIT_IDEAL')]:
        data = dict(parameters=['x', 'y'], unit_polynomials=['x'],
                    generators=[['x*x+y', '0', '1'], ['y*y', '0', '1']], max_power=maximum)
        assert certificate(data)['result'] == expected
    result = certificate(common | dict(unit_polynomials=['x*x+1'],
                         generators=[['x', '1', 'x*x+1']]))
    assert result['result'] == 'CERTIFIED_UNIT_IDEAL'
    result = certificate(common | dict(unit_polynomials=['x'],
                         generators=[['x*x', '0', 'x'], ['0', '0', '1']]))
    assert result['result'] == 'CERTIFIED_UNIT_IDEAL'
    assert result['normalized_generators'] == 1
    for exponent, expected in [(1, 'UNKNOWN'), (2, 'CERTIFIED_TARGET_MEMBERSHIP')]:
        result = certificate(common | dict(generators=[['x*x', '0', '1']],
                             complex_target=['x', '0'], target_power=exponent))
        assert result['result'] == expected
    result = certificate(common | dict(generators=[['x', '1', '1']],
                         complex_target=['x', '1'], include_witness=True))
    assert result['result'] == 'CERTIFIED_TARGET_MEMBERSHIP'
    assert result['conjugate_identity'] == 'PASS'
    assert len(result['witness_coefficients']) == len(result['normalized_generator_polynomials']) == 1
    for triple in [['1', '0', 'x'], ['1', '0', '0'], ['0.5', '0', '1']]:
        try:
            certificate(common | dict(generators=[triple]))
        except (AssertionError, ValueError):
            pass
        else:
            raise AssertionError('Invalid denominator or inexact coefficient accepted')
    return 'PASS: mixed norm roots, proper ideals, exact lifts and conjugates, target membership/powers, witness export and rejected invalid inputs.'


if __name__ == '__main__':
    print(check())
