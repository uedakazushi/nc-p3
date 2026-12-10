#!/usr/bin/env python3
"""A rank-one outer product with no globally invertible reference pivot."""
from prepare_external_plucker_ideals import prepare
from verify_external_complex_ideal import certificate


def check():
    data = dict(parameters=['x', 'y'], unit_polynomials=['1'],
                matrix=[[[s, '0', '1'] for s in row] for row in
                        [['x*y', 'x*(1-y)'], ['(1-x)*y', '(1-x)*(1-y)']]],
                row_sets=[[0], [1]], column_sets=[[0], [1]],
                reference_rows=[0], reference_columns=[0])
    result = prepare(data)
    assert result['exact_factor_and_multiplier_identities'] == 'PASS'
    # Neither x nor y was inverted; the two pairs still cover all of A^2.
    for key in ['row_ideal_input', 'column_ideal_input']:
        assert result[key]['unit_polynomials'] == ['1']
        assert certificate(result[key])['result'] == 'CERTIFIED_UNIT_IDEAL'
    bad = data | dict(matrix=[[['x', '0', '1'], ['y', '0', '1']],
                              [['1-x', '0', '1'], ['1-y', '0', '1']]])
    try:
        prepare(bad)
    except AssertionError as error:
        assert 'nonunit pole' in str(error)
    else:
        raise AssertionError('A nonunit pole was accepted as a regular factor')
    return 'PASS: exact row/column factors across zero reference pivots and rejection of a nonunit column pole.'


if __name__ == '__main__':
    print(check())
