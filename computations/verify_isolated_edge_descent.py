"""Two exact marked Schur charts on a nonfinite AS point correspondence over QQ."""
from itertools import combinations

import sympy as sp

from verify_companion_schur_chart import chart


def relations():
    columns = []
    for i, j in combinations(range(4), 2):
        relation = sp.zeros(16, 1)
        relation[4*i+j] = relation[4*j+i] = 1
        if j != 3:
            relation[15] = 2
        columns.append(relation)
    return sp.Matrix.hstack(*columns)


def coordinates(sign):
    # Inverse of the basis (e_i - sign e_3, e_3) for 0 <= i < 3.
    result = sp.eye(4)
    for i in range(3):
        result[3, i] = sign
    return result


def traceless(matrix):
    return matrix - sp.trace(matrix)*sp.eye(3)/3


def verify(sign):
    R = sp.kronecker_product(coordinates(sign), coordinates(-sign))*relations()
    assert R[15, :] == sp.zeros(1, 6)
    jacobian = R[[12, 13, 14, 3, 7, 11], :]
    normalized = R*jacobian.inv()
    Q = [traceless(sp.Matrix(3, 3, lambda a, c: normalized[4*b+c, a]))
         for b in range(3)]
    F = [traceless(sp.Matrix(3, 3, lambda b, d: normalized[4*b+c, 3+d]))
         for c in range(3)]
    data = chart(F, Q)
    assert len(data['pivot_columns']) == 47 and data['pivot_determinant']
    return jacobian.det(), data['differential_rank']


if __name__ == '__main__':
    for sign in (1, -1):
        result = verify(sign)
        assert result == (16*sign, 14)
        print(sign, result)
