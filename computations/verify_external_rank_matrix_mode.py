#!/usr/bin/env python3
"""Check matrix reuse, exact parsing, and the original relation input path.

The polynomial-ring example has fourth quotient Sym^4(Q^4), dimension35,
entirely in the trivial rotation character. This supplies independently known
Fourier ranks35,120,66. The supplied-matrix example retains a genuine rank
drop at x=1 and must never report an original cyclic quotient dimension.
"""
from copy import deepcopy
from contextlib import redirect_stdout
from io import StringIO

from exact_mpoly_backend import flint_polynomials
from verify_external_fourier_rank_cover import certificate, triangular_rank_two


def run(data):
    with redirect_stdout(StringIO()):
        return certificate(data)


def verify():
    common = dict(parameters=['x'], unit_polynomials=['x'], rational_character_blocks=True,
                  factor_unit_polynomials=True, localized_unit_arithmetic=True,
                  fractional_residue=True, unit_elimination_only=True,
                  prime=97, sqrt_minus_one=22, samples=[])
    matrices = common | dict(expected_ranks=[2, 2, 1], input_reduced_blocks=[
        {'sector': 0, 'matrix': [['x', 'x+1'], ['0', '1/x']]},
        {'sector': 1, 'matrix': [['1', '0'], ['0', 'x-1']]},
        {'sector': 2, 'matrix': [['0', 'x']]}])
    for native in (False, True):
        data = matrices | {'native_rational_input': native}
        answer = run(data)
        assert [b['rank_lower_bound'] for b in answer['character_certificates']] == [2, 1, 1]
        assert answer['result'] == 'PARTIAL'
        assert answer['four_vertex_cyclic_quotient_dimension_upper_bound'] is None
        assert answer['input_kind'] == 'supplied_matrix'
        for invalid in ('1/(x-1)', '1.5'):
            bad = deepcopy(data)
            bad['input_reduced_blocks'][0]['matrix'][0][0] = invalid
            try:
                run(bad)
            except AssertionError:
                pass
            else:
                raise AssertionError('Invalid denominator or inexact literal accepted')

    relations, columns = [], []
    for i in range(4):
        for j in range(i+1, 4):
            row = ['0']*16
            row[4*i+j], row[4*j+i] = '1', '-1'
            relations.append(row)
            columns.append(4*i+j)
    polynomial_ring = common | dict(unit_polynomials=['1'], relations=relations,
                                   rank_columns=columns, expected_ranks=[35, 120, 66])
    for native in (False, True):
        answer = run(polynomial_ring | {'native_rational_input': native})
        assert [b['rank_lower_bound'] for b in answer['character_certificates']] == [35, 120, 66]
        assert answer['result'] == 'PASS'
        assert answer['four_vertex_cyclic_quotient_dimension_upper_bound'] == 35
        assert answer['input_kind'] == 'relation_fourier_block'
    triangular = dict(parameters=['x', 'y'], unit_polynomials=['x'],
                      blocks=[{'sector': 0, 'matrix': [['x+y', 'x-y', '0'], ['0', '0', 'x']]}])
    with redirect_stdout(StringIO()):
        answer = triangular_rank_two(triangular, 0, [0], [0, 1], [2, 1])
    assert answer['supplied_residual_rank_lower_bound'] == 2
    assert answer['blocks'][0]['localized_lift_identity']
    assert answer['blocks'][1]['unit_pivots'] == 1
    triangular['blocks'][0]['matrix'][0][2] = '1'
    try:
        triangular_rank_two(triangular, 0, [0], [0, 1], [2, 1])
    except AssertionError:
        pass
    else:
        raise AssertionError('Invalid triangular zero pattern accepted')
    return 'PASS: both parsers, retained rank-drop boundary, original polynomial-ring ranks35/120/66.'


if __name__ == '__main__':
    with flint_polynomials():
        print(verify())
