"""A rational pencil with exactly three graph edges and a product of two lines."""

from itertools import combinations, product
import sympy as s

I = s.eye(4)
P = s.Matrix([[1, 0, 2], [0, 1, 0], [2, 0, 1]])
g = s.Matrix([[0, -5, 0, 10], [-32, 0, 12, 0], [0, -10, 0, 22], [-12, 0, 6, 0]]) / 2
h = s.Matrix([[0, -6, 0, 12], [50, 0, -10, 0], [0, -12, 0, 144], [10, 0, -5, 0]]) / 15
x = s.symbols("x:4")


def pencil():
    A = I[:, :3] * P * I[:, :3].T
    B = I[:, 1:] * P * I[:, 1:].T
    assert g.det() * h.det() and g * A * h.T == A + 3 * B and g * B * h.T == -3 * A - B
    W = s.zeros(16, 16)  # rows (i,l), columns (j,k)
    for j, k in product(range(2), repeat=2):
        m = I[:, j : j + 3] * P * I[:, k : k + 3].T
        W[:, 4 * j + k] = m.reshape(16, 1)
        W[:, 4 * (j + 2) + k + 2] = (g * m * h.T).reshape(16, 1)
    S = W[:, [0, 1, 4, 5, 11, 14]]
    assert S.rank() == W.rank() == 6
    coeff = (
        s.Matrix(
            [
                [0, -8, -24, 0, 1, -46],
                [136, 0, 0, 0, 0, 0],
                [72, 0, 0, 0, 0, 0],
                [0, 20, 0, 0, 0, 4],
            ]
        )
        / 4
    )
    Z = s.zeros(16, 16)
    for n, j in enumerate([2, 3, 6, 7]):
        Z[:, j] = S * coeff[n, :].T
    return W, Z


def cubic_rank(m, rev):
    row = s.Matrix([x])
    a = (s.kronecker_product(I, row) if rev else s.kronecker_product(row, I)) * m
    polys = [
        s.Poly(a.extract(r, c).det(), *x).as_dict()
        for r, c in product(combinations(range(4), 3), combinations(range(6), 3))
    ]
    mons = sorted(set().union(*polys))
    return s.Matrix([[p.get(e, 0) for e in mons] for p in polys]).rank()


def check(W, scale):
    def entry(u, p, q):
        seq = [p // 4, p % 4, q // 4, q % 4]
        i, j, k, l = seq[4 - u :] + seq[: 4 - u]
        return W[4 * i + l, 4 * j + k]

    cuts = [s.Matrix(16, 16, lambda i, j: entry(u, i, j)) for u in range(4)]
    R = [s.Matrix.hstack(*m.columnspace()) for m in cuts]
    T = [m.reshape(64, 4) for m in cuts]
    assert all(r.cols == 6 and t.rank() == 4 for r, t in zip(R, T))
    assert W[:, [8, 9, 12, 13]].is_zero_matrix

    def intersections(bases):
        return [
            2 * a.cols * 4
            - s.kronecker_product(a, I).row_join(s.kronecker_product(I, b)).rank()
            for a, b in zip(bases, bases[1:] + bases[:1])
        ]

    triples = intersections(R)
    assert triples == [4] * 4
    tops = intersections(T)
    assert tops == ([1] * 4 if scale else [1, 1, 2, 1])
    print("parameter", scale, "triples", triples, "tops", tops, flush=True)
    if scale:
        ranks = [[cubic_rank(r, rev) for rev in [False, True]] for r in R]
        assert ranks == [[20, 20], [16, 16], [20, 20], [20, 20]]
        print("cubic ranks", ranks)


if __name__ == "__main__":
    base, change = pencil()
    check(base, 0)
    check(base + change, 1)
