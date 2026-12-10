#!/usr/bin/env python3
"""A graph whose residue zeros are excluded by the original pencil open set."""
from prepare_external_monic_graph import prepare
from verify_external_complex_ideal import certificate


def check():
    data = dict(parameters=['x', 'xi'], pencil_variable='xi',
                unit_polynomials=['1', 'xi', 'xi-1'],
                generators=[['xi-x', '0', '1'], ['x*(x-1)', '0', '1']])
    result = prepare(data)
    assert result['monic_combination_and_division_identities'] == 'PASS'
    assert not result['graph_disjoint_from_supplied_open']
    target = result['target_input']
    assert certificate(target)['result'] == 'CERTIFIED_TARGET_MEMBERSHIP'
    without_target = {k: v for k, v in target.items() if k != 'complex_target'}
    assert certificate(without_target)['result'] == 'UNKNOWN'
    empty = prepare(data | dict(unit_polynomials=['1', 'xi-x']))
    assert empty['graph_disjoint_from_supplied_open'] and empty['target_input'] is None
    bad = data | dict(generators=[['x*xi+1', '0', '1']])
    try:
        prepare(bad)
    except AssertionError as error:
        assert 'Leading ideal' in str(error)
    else:
        raise AssertionError('An unproved leading ideal was treated as a unit')
    return 'PASS: exact monic graph, excluded residue zeros via target membership, empty graph and unresolved leading ideal.'


if __name__ == '__main__':
    print(check())
