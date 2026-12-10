#!/usr/bin/env python3
"""Independent known-rank examples for the paired complex verifier."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile

def check():
    script = Path(__file__).with_name('verify_external_complex_rank.py')
    common = dict(parameters=['p', 'm', 'eta', 'xi'], unit_polynomials=['1'], pencil_variable='xi', expected_rank=2)

    def real(matrix):
        return [[[v, '0', '1'] for v in row] for row in matrix]
    cases = [(common | dict(matrix=real([['xi', 'xi+1'], ['xi-1', 'xi']])), 2), (common | dict(matrix=real([['xi', 'xi'], ['xi', 'xi+1']])), 1), (common | dict(matrix=[[['xi', '0', '1'], ['xi', '1', '1']], [['xi', '-1', '1'], ['xi', '0', '1']]]), 2), (common | dict(matrix=[[['p', '1', '1']]], expected_rank=1), 0), (common | dict(matrix=[[['p', '1', '1']]], expected_rank=1, unit_polynomials=['p^2+1']), 1)]
    relations = []
    for i in range(4):
        for j in range(i + 1, 4):
            row = ['0'] * 16
            row[4 * i + j], row[4 * j + i] = ('1', '-1')
            relations.append(row)
    cases.append((common | dict(relations=relations, expected_rank=60), 60))
    combination = dict(column=0, replace_row=0, expected_entry=['1','0','1'], terms=[
        dict(row=0, coefficient=['1','0','1']), dict(row=1, coefficient=['-1','0','1'])])
    cases.append((common | dict(matrix=real([['p'],['p-1']]), expected_rank=1,
                               row_combinations=[combination]), 1))
    for pencil in (False, True):
        limited = common | dict(matrix=real([['1', '0'], ['0', '1']]), max_whole_pivots=1)
        if not pencil:
            limited.pop('pencil_variable')
        cases.append((limited, 1))
    cases.append((common | dict(matrix=real([['1']]), max_whole_pivots=0, expected_rank=1), 0))
    with tempfile.TemporaryDirectory(prefix='nc-p3-complex-checks-') as directory:
        src, dst = (Path(directory) / 'input.json', Path(directory) / 'output.json')
        for data, expected in cases:
            src.write_text(json.dumps(data))
            subprocess.run([sys.executable, str(script), '--input', str(src), '--output', str(dst)], capture_output=True, text=True, check=True)
            answer = json.loads(dst.read_text())
            assert answer['complex_rank_offset'] == expected
            assert answer['realification_rank_offset'] == 2 * expected
            assert answer['needed_rank'] == data['expected_rank'] - expected
            assert answer['row_combinations_verified'] == len(data.get('row_combinations', []))
            if 'max_whole_pivots' in data:
                assert answer['stopped_at_pivot_limit']
                assert answer['whole_pivot_limit'] == data['max_whole_pivots']
        bad = common | dict(matrix=[[['0', '0', '0']]])
        src.write_text(json.dumps(bad))
        run = subprocess.run([sys.executable, str(script), '--input', str(src), '--output', str(dst)], capture_output=True, text=True)
        assert run.returncode != 0
        bad = common | dict(matrix=real([['1-p'], ['p^2-p+1']]), expected_rank=1,
                            row_combinations=[dict(column=0, replace_row=0, terms=[
                                dict(row=0, coefficient=['p','0','1']),
                                dict(row=1, coefficient=['1','0','1'])])])
        src.write_text(json.dumps(bad))
        run = subprocess.run([sys.executable, str(script), '--input', str(src), '--output', str(dst)], capture_output=True, text=True)
        assert run.returncode != 0  # The displayed combination is1, but its replacement coefficient p is not a unit.
    return 'PASS: known ranks, norm units, full row combination, rejected invalid denominators/replacements, and exact residuals at pivot limits0/1.'
if __name__ == '__main__':
    print(check())
