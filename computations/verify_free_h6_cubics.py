#!/usr/bin/env python3
"""Rank stratification of the original free H6 scalar cubic products."""
import sympy as sp
import cubic_cone_genus_two_cusp_double_joint_free_two_six as source


CUBIC_PIVOTS = {
    'linear': [
        (0, 0), (8, 1), (14, 2), (16, 6), (26, 3),
        (21, 4), (22, 7), (24, 21), (57, 46), (30, 22),
        (28, 11), (32, 8), (29, 9), (36, 24), (37, 23),
        (38, 12), (44, 15), (34, 13), (35, 26), (40, 36),
        (48, 30), (54, 52), (53, 40), (42, 25), (45, 38),
        (46, 33), (61, 54), (47, 31), (58, 53), (50, 43),
        (41, 28), (64, 55), (51, 34), (43, 27), (60, 48),
        (56, 47), (55, 35), (52, 20), (59, 45), (62, 51),
    ],
    'square': [
        (68, 54), (69, 55), (66, 51), (64, 50), (61, 48),
        (58, 47), (54, 46), (0, 0), (8, 1), (14, 2),
        (16, 6), (21, 3), (22, 7), (24, 21), (65, 45),
        (62, 35), (50, 40), (51, 31), (55, 32), (36, 23),
        (46, 30), (45, 16), (59, 34), (60, 20), (56, 19),
        (47, 25), (28, 4), (29, 8), (30, 22), (38, 5),
        (34, 12), (40, 15), (35, 26), (42, 24), (52, 17),
        (41, 27), (43, 13), (48, 14),
    ],
}


def verify_scalar_cubics(chart, data=None):
    if data is None:
        data = source.model(chart)
    matrix, _, _, _ = source.relation_operator(data, 3, False)
    field = sp.QQ.frac_field(*data['parameters'])
    rows = {
        i: {j: field.from_sympy(x) for j, x in enumerate(row) if x}
        for i, row in enumerate(matrix.tolist())
    }
    determinant = field.one
    for i, j in CUBIC_PIVOTS[chart]:
        pivot = rows.pop(i)
        pivot_value = pivot.pop(j)
        determinant *= pivot_value
        for row in rows.values():
            if j not in row:
                continue
            scale = row.pop(j)/pivot_value
            for k, x in pivot.items():
                value = row.get(k, field.zero) - scale*x
                if value:
                    row[k] = value
                else:
                    row.pop(k, None)
    rows = {i: row for i, row in rows.items() if row}
    b = source.b
    expected = (-b**29*(b+1)**4 if chart == 'linear' else b**25*(b+1)**3)
    assert determinant == field.from_sympy(expected)
    if chart == 'linear':
        assert len(CUBIC_PIVOTS[chart]) == 40 and not rows
        return
    assert len(CUBIC_PIVOTS[chart]) == 38
    h = field.from_sympy(b*b+b+1)
    assert {j for row in rows.values() for j in row} == {9, 11}
    for row in rows.values():
        for value in row.values():
            quotient = value/h
            assert source.common.unit_on_chart(quotient.denom.as_expr(),
                                                data['unit_factors'])
    assert set(rows[32]) == {11}
    assert rows[32][11] == h and rows[37][9] == -h/field.from_sympy(b)


if __name__ == '__main__':
    for name in CUBIC_PIVOTS:
        verify_scalar_cubics(name)
        print(name, 'scalar cubic ranks verified')
