"""All-parameter tangents on the reflected repeated Bell surface.

Unit maximal minors cover Q[s,c,1/(s*c*(s^4-1)*(c^2-1))],
and Q[s,1/(s*(s^4-1))] on each c=+/-1 curve.  No sampling.
"""
import json
from functools import lru_cache
from itertools import product

import sympy as sp

from verify_split_repeated_surface import (
    S, C, surface, tangent_blocks, character_kernel, diagonal_equivalence,
)
from verify_finite_torus_all_tangents import rank_chart, unit_part_removed


def certificate(matrix, symbols, units):
    @lru_cache(None)
    def unit(value):
        return unit_part_removed(value, symbols, units) == 1

    rows, cols = rank_chart(matrix)
    generic_rank = len(cols)
    determinant = sp.factor(matrix.extract(rows, cols).det(method='domain-ge'))
    if not unit(determinant):
        current = matrix.copy()
        row_names, col_names = list(range(matrix.rows)), list(range(matrix.cols))
        rows, cols = [], []
        while current.rows and current.cols:
            candidates = sorted((sp.count_ops(current[i, j]), i, j)
                                for i in range(current.rows) for j in range(current.cols)
                                if current[i, j])
            pivot = next(((i, j) for _, i, j in candidates if unit(current[i, j])), None)
            if pivot is None:
                break
            i, j = pivot
            rows.append(row_names[i])
            cols.append(col_names[j])
            ri = [x for x in range(current.rows) if x != i]
            cj = [x for x in range(current.cols) if x != j]
            current = sp.Matrix([[sp.cancel(current[x, y]
                                - current[x, j]*current[i, y]/current[i, j])
                                  for y in cj] for x in ri])
            row_names, col_names = [row_names[x] for x in ri], [col_names[x] for x in cj]
        determinant = sp.factor(matrix.extract(rows, cols).det(method='domain-ge'))
    assert len(cols) == generic_rank and unit(determinant)
    return {'rows': rows, 'columns': cols, 'unit_maximal_minor': str(determinant),
            'kernel': matrix.cols-generic_rank}


def verify():
    tensor = surface(S, C)
    pairs = sorted(product(range(4), repeat=2), key=lambda q: q[0] <= q[1])[:6]
    units = (S, S-1, S+1, S**2+1, C)
    pivots = []
    for cut in range(4):
        matrix = sp.Matrix([[tensor.get((a+b)[-cut:]+(a+b)[:-cut] if cut else a+b, 0)
                             for a in pairs] for b in pairs])
        determinant = sp.factor(matrix.det())
        assert unit_part_removed(determinant, (S, C), units) == 1
        pivots.append(str(determinant))
    raw = [(h, sp.Matrix([[sp.sympify(v.replace('^', '**'), locals={'s': S, 'c': C})
                           for v in row] for row in rows]))
           for h, words, rows in tangent_blocks(tensor)]
    assert len(raw) == 25
    assert sum(m.rows for h, m in raw) == 200
    assert sum(m.cols for h, m in raw) == 256
    charts = []
    for sign in (None, 1, -1):
        entries = []
        for h, m in raw:
            entry = certificate(m if sign is None else m.subs(C, sign),
                                (S, C) if sign is None else (S,),
                                units+(C-1, C+1) if sign is None else units[:-1])
            absolute = tuple(sorted(map(abs, h)))
            expected = {(0, 0): 13, (0, 2): 5, (1, 1): 8}.get(absolute, 0)
            if sign is not None and absolute in ((1, 3), (2, 2)):
                expected = 1
            assert entry['kernel'] == expected
            entries.append({'character': h, **entry})
        tangent = sum(e['kernel'] for e in entries)
        assert tangent == (65 if sign is None else 77)
        charts.append({'c': 'c^2!=1' if sign is None else sign,
                       'affine_tangent': tangent, 'certificates': entries})
    inversion = (2, 3, 0, 1)
    for sign in (sp.Integer(1), sp.Integer(-1)):
        special = surface(S, sign)
        words = tuple(sorted(special))
        assert {tuple(inversion[j] for j in q) for q in words} == set(words)
        ratios = [sp.factor(special[tuple(inversion[j] for j in q)]/special[q])
                  for q in words]
        diagonal_equivalence(character_kernel(words), ratios)
    return {'domain': 's*c*(s^4-1)!=0', 'four_adjacent_pivots': pivots, 'charts': charts,
            'exceptional_torus_inversion': inversion,
            'inversion_certificate': 'Full saturated integer character kernel at both signs',
            'limits': 'Tangent ranks alone do not identify all component germs. '
                      'The separate codimension-one inversion lemma proves full '
                      'attracting-fiber containment at c=+/-1.'}


if __name__ == '__main__':
    print(json.dumps(verify(), indent=2))
