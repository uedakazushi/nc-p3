"""Tangent spaces of the three decompositions of a plane conic pencil."""
from itertools import combinations, combinations_with_replacement, product
from sympy import Matrix, zeros

pairs = [(0, 1), (0, 2), (1, 2)]
basis = list(combinations_with_replacement(range(4), 3))
unit = [tuple(int(i == j) for j in range(4)) for i in range(4)]


def lines(first, second):
    return [tuple(unit[i][k]+s*unit[j][k] for k in range(4))
            for i, j in [first, second] for s in [1, -1]]


def logarithm(forms, weights):
    column = zeros(80, 1)
    for a, b, c, d in product(*[[(i, z) for i, z in enumerate(v) if z] for v in forms]):
        terms = [a, b, c, d]
        coeff = a[1]*b[1]*c[1]*d[1]
        for j, w in enumerate(weights):
            m = sorted(terms[k][0] for k in range(4) if k != j)
            column[20*terms[j][0]+basis.index(tuple(m))] += w*coeff
    return column


def branch(forms, dim=4):
    columns = []
    for i in range(4):
        for v in unit[:dim]:
            changed = forms.copy()
            changed[i] = v
            columns.append(logarithm(changed, (1, 1, -1, -1)))
    for i in range(3):
        columns.append(logarithm(forms, [int(j == i)-int(j == 3) for j in range(4)]))
    return Matrix.hstack(*columns)


def ranks(dim=4):
    data = [branch(lines(a, b), dim) for a, b in combinations(pairs, 2)]
    return [Matrix.hstack(*data[:i]).to_DM().rank() for i in (1, 2, 3)]


if __name__ == "__main__":
    print("Plane", ranks(3))
    print("Ambient", ranks())


def minor():
    """Use exact pivots on the ordered matrix; retain the 21 by 21 witness."""
    full = Matrix.hstack(*[branch(lines(a, b)) for a, b in combinations(pairs, 2)])
    cols = list(full.to_DM().rref()[1])
    half = full[:, cols]
    rows = list(half.T.to_DM().rref()[1])
    return rows, cols, half[rows, :].det(method="domain-ge")
