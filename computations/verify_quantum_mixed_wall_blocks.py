"""Independent symbolic kernel test for binary deviations at a normalized quantum volume."""
from itertools import permutations, product
from sympy import Matrix, Poly, gcd_list, symbols

r = symbols('r')
cuts = ((0, 1, 2, 3), (1, 2, 3, 0))
kernel = ({(0, 0): 1}, {(1, 1): 1}, {(1, 0): 1, (0, 1): -r})

for ones in range(1, 4):
    words = sorted(set(permutations((1,) * ones + (0,) * (4 - ones))))
    rows = []
    for a, b, c, d in cuts:
        for left, right in product(kernel, repeat=2):
            row = [left.get((w[a], w[b]), 0) * right.get((w[c], w[d]), 0) for w in words]
            if any(row):
                rows.append(row)
    matrix = Matrix(rows)
    assert matrix.rows == matrix.cols == len(words)
    assert Poly(matrix.det(), r).monic().as_expr() == r**4 - 1
    cofactors = [matrix.minor(i, j) for i, j in product(range(matrix.rows), repeat=2)]
    assert gcd_list(cofactors) == 1
    print(ones, matrix.rows, 'ones, equations; determinant =', matrix.det())

words = list(permutations(range(4)))
incidence = []
for a, b, c, d in cuts:
    for i, j in ((i, j) for i in range(4) for j in range(i + 1, 4)):
        incidence.append([int({w[a], w[b]} == {i, j}) for w in words])
assert Matrix(incidence).rank() == 11
print('PASS: 11 neutral equations; each of three binary systems has a single simple wall factor.')
