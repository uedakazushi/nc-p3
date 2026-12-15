"""Normal spaces to the adjacent rank-six loci at a sum of six products."""
from itertools import combinations

from sympy import GF, Matrix, eye, kronecker_product, ones


def columns(i):
    last = Matrix([1, 2 + i, 4 + i**2, 30 + i**3])
    points = eye(4).row_join(ones(4, 1)).row_join(last)
    assert all(points[:, list(c)].det() for c in combinations(range(6), 4))
    return points


def equations(x, y):
    pair = Matrix.hstack(*(kronecker_product(x[:, j], y[:, j]) for j in range(6)))
    rows = Matrix.vstack(*(v.T for v in pair.T.nullspace()))
    assert rows.shape == (10, 16) and rows.rank() == 10 and (rows * pair).is_zero_matrix
    return rows


def main():
    points = [columns(i) for i in range(4)]
    rows = [equations(points[i], points[(i + 1) % 4]) for i in range(4)]
    first = kronecker_product(rows[0], rows[2])
    second = kronecker_product(rows[1], rows[3])
    # At column abcd of the output read column bcda of the second block.
    order = [4 * (j % 64) + j // 64 for j in range(256)]
    matrix = first.col_join(second[:, order])
    assert matrix.shape == (200, 256)
    _, integral = matrix.to_DM().clear_denoms(convert=True)
    assert integral.convert_to(GF(1009)).rank() == 178
    print("PASS: 60 nonzero minors over Q, normal rank at least 178 via F_1009")


if __name__ == "__main__":
    main()
