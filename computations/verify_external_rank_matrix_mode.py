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
from verify_external_factor_exclusions import verify as verify_ideals
from verify_external_matrix_pullback import pullback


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
    higher = common | dict(unit_polynomials=[], expected_ranks=[1, 0, 0],
                           input_reduced_blocks=[{'sector': 0, 'matrix': [['x**2'], ['x**2-1']]}],
                           native_rational_input=True, pencil_preserving_variable='x',
                           general_elimination_from_start=True,
                           bezout_certificate={'0': [[0, 2, [[0, '1'], [1, '-1']]]]})
    with redirect_stdout(StringIO()):
        answer = certificate(higher, sectors=[0])
    assert answer['result'] == 'PASS'
    assert answer['character_certificates'][0]['bezout_combinations'] == 1
    pair = common | dict(parameters=['x', 'y'], expected_ranks=[1, 0, 0],
                         input_reduced_blocks=[{'sector': 0, 'matrix': [['x+y'], ['x-y']]}],
                         native_rational_input=True, pair_unit_terms=10)
    with redirect_stdout(StringIO()):
        answer = certificate(pair, sectors=[0])
    assert answer['result'] == 'PASS'
    assert answer['character_certificates'][0]['bezout_combinations'] == 1
    for native in (False, True):
        answer = verify_ideals(dict(parameters=['x', 'y'], unit_polynomials=['x'],
                                    ideals=[['0', 'x+y', 'x-y']], native_polynomials=native))
        assert answer['ideals'][0]['unit_product_power'] == 1
        answer = verify_ideals(dict(parameters=['x', 'y'], unit_polynomials=['x+y'],
                                    factors=['x', 'y', 'x**2', 'y**2'], pairs=[[0, 1], [2, 3]],
                                    max_power=3, native_polynomials=native))
        assert [r['unit_product_power'] for r in answer['pairs']] == [1, 3]
    cover = dict(parameters=['x', 'y'], unit_polynomials=['1'],
                 product_generators=['0', 'x*y**2', '(x-1)*y', 'y-1'])
    answer = verify_ideals(cover)
    assert answer['result'] == 'CERTIFIED_COVER'
    assert answer['zero_generators'] == 1 and len(answer['minimal_transversals']) == 2
    answer = verify_ideals(cover | {'product_generators': ['x*y', 'x*(y-1)']})
    assert answer['result'] == 'UNKNOWN'
    assert len(answer['minimal_transversals']) == 2
    answer = verify_ideals(cover | {'product_generators': ['x', '2']})
    assert answer['result'] == 'CERTIFIED_COVER' and not answer['minimal_transversals']
    import sympy as sp
    image = pullback(dict(parameters=['x', 'y'], unit_polynomials=['x', 'y'],
                         blocks=[{'sector': 0, 'matrix': [['x', 'x*y-1'],
                             ['1/(x*y)', '1/x']]}]), 'x', '1', 'y')
    y = sp.Symbol('y')
    expected = [[1/y, 0], [1, y]]
    for row, correct in zip(image['blocks'][0]['matrix'], expected):
        assert all(sp.cancel(sp.sympify(v.replace('^', '**'))-w) == 0
                   for v, w in zip(row, correct))
    try:
        pullback(dict(parameters=['x', 'y'], unit_polynomials=['x*y-1'],
                      blocks=[]), 'x', '1', 'y')
    except AssertionError:
        pass
    else:
        raise AssertionError('Empty inverse image accepted')
    zero_minor = common | dict(parameters=['x', 'y'], expected_ranks=[2, 0, 0],
                              input_reduced_blocks=[{'sector': 0,
                                  'matrix': [['x+y', 'x+y'], ['x-y', 'x-y']]}],
                              unit_elimination_only=False, native_rational_input=True,
                              native_determinants=True, compute_selected_minors_only=True,
                              samples=[{'values': [2, 1], 'rows': [0, 1], 'columns': [0, 1]}])
    with redirect_stdout(StringIO()):
        answer = certificate(zero_minor, sectors=[0])
    assert answer['result'] == 'PARTIAL'
    assert answer['character_certificates'][0]['selected_minors'] == []
    return 'PASS: both parsers, retained rank-drop boundary, original polynomial-ring ranks35/120/66.'


if __name__ == '__main__':
    with flint_polynomials():
        print(verify())
