#!/usr/bin/env python3
"""Checks at nonreal parameters where conjugating the point gives a wrong rank."""
from verify_external_complex_point import certificate


def check():
    common = dict(parameters=['x'], values=[['0', '1']], unit_polynomials=['x'])
    one = dict(rows=[0], columns=[0])
    result = certificate(common | dict(matrix=[[['x', '1', '1']]], selections=[one]))
    assert result['character_ranks'] == [1, 0]
    assert result['realification_rank'] == 1
    assert result['selected_minors'][0]['determinants'] == [['0', '2'], ['0', '0']]
    matrix = [[['0', '0', '1'], ['1', '0', '1']],
              [['0', '1', '1'], ['0', '0', '1']]]
    result = certificate(common | dict(matrix=matrix,
                         selections=[dict(rows=[0, 1], columns=[0, 1])]))
    assert result['character_ranks'] == [2, 2]
    assert result['selected_minors'][0]['determinants'] == [['0', '-1'], ['0', '1']]
    for change in [dict(unit_polynomials=['x*x+1']), dict(values=[['0.5', '0']]),
                   dict(matrix=[[['1', '0', 'x*x+1']]])]:
        data = common | dict(matrix=[[['1', '0', '1']]]) | change
        try:
            certificate(data)
        except AssertionError:
            pass
        else:
            raise AssertionError('Invalid point, denominator or float accepted')
    return 'PASS: same nonreal parameter point, unequal character ranks, exact determinants and rejected invalid evaluations.'


if __name__ == '__main__':
    print(check())
