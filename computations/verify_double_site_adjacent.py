"""Two null pairs for a nonzero nilpotent commutator. Polynomial identities over Q."""

import sympy as s
from verify_double_site_invertible import blocks


def verify():
    inputs = blocks()
    F, _, (A, B, C, D, P, R) = inputs
    x, y = s.symbols("x y")
    rows = [
        ([x, 0, 0, y, 1, 0], [2 * y, 0, 1, 0, 0, 0, 0, 0], [y, 0, 1, 0, 0, 0, y, 0]),
        ([0, 1, 0, y, 0, 0], [0, 0, 0, 0, 1, 0, 0, 0], [0, 0, 0, 1, 0, 0, 0, 1]),
    ]
    m, n = P * R[:, 0]
    for i, (data, row, col) in enumerate(rows):
        G = F.subs(dict(zip([*A[:3], *C[:3]], data)))
        U, V, W = G[:8, :8], G[:8, 8:], G[8:, :8]
        f = s.Matrix([row])
        g = s.Matrix(col)
        assert (f * U).expand().is_zero_matrix and (U * g).expand().is_zero_matrix
        l = f * V
        h = W * g
        assert U.to_DM().rank() == 6
        if not i:
            assert (
                (s.Matrix([l[6], l[7], h[2], h[6]]) - s.Matrix([n, -m, -m, -n]))
                .expand()
                .is_zero_matrix
            )
        else:
            assert (
                (s.Matrix([l[6], l[7], h[1], h[5]]) - s.Matrix([-n, m, -2 * m, -2 * n]))
                .expand()
                .is_zero_matrix
            )
    print(
        "PASS over Q: two generic ranks six, kernel vectors and four entries in each chart."
    )

    commuting(inputs)


def commuting(inputs):
    F, _, (A, B, C, D, P, R) = inputs
    Z = F[8:, 8:]
    assert (
        Z.to_DM().det().as_expr() + 4 * R.det() ** 4 * (B * D - D * B).det() ** 2
    ).expand() == 0
    x, y, u, l = s.symbols("x y u l")
    p, q, r, t = P
    a, b, c, d = R
    I = s.eye(8)
    e = [I[:, j] for j in range(8)]
    subst = dict(zip(R, l * P.adjugate()))
    test = F.subs(subst).subs(dict.fromkeys([*A[:3], *C[:3]], 0))
    assert (
        test[:8, 8:].to_DM().det().as_expr() + 4 * l**8 * (q - r) ** 4 * P.det() ** 6
    ).expand() == 0
    for nil in [False, True]:
        L = s.Matrix([[0, 1], [0, 0]]) if nil else s.diag(1, -1)
        mats = [x * L, y * L]
        if nil:
            left = [e[6], e[2] + e[4] + e[7]]
            right = [e[5], e[2] + e[7]]
            other = [e[4], e[0] + e[5] + e[6]]
            dual = [e[2], e[5] + e[6]]
        else:
            left = other = [e[0], e[7]]
            right = dual = [e[0] + e[6], -e[3] + e[7]]

        def check(G, ls, rs, pairs):
            f = s.Matrix.hstack(*ls).T
            g = s.Matrix.hstack(*rs)
            U, V, W = G[:8, :8], G[:8, 8:], G[8:, :8]
            assert (f * U).expand().is_zero_matrix and (U * g).expand().is_zero_matrix
            for i, (j, (X, Y, Z)) in enumerate(pairs):
                col = [2 * j, 2 * j + 1, 2 * j + 4, 2 * j + 5]
                # Diagonal pair occupies disjoint triples and disjoint groups of four.
                lrow = (f * V)[i, 3 * j : 3 * j + 3]
                rcol = (W * g).extract(col, [i])
                assert (lrow - s.Matrix([[-2 * X, Y, -Z]])).expand().is_zero_matrix
                z = 1 if nil else 2
                assert (rcol - z * s.Matrix([X, -Y, Z, -X])).expand().is_zero_matrix
            if nil:
                j = 1 - pairs[0][0]
                assert (f * V)[:1, 3 * j : 3 * j + 3].is_zero_matrix
                assert (
                    (W * g)
                    .extract([2 * j, 2 * j + 1, 2 * j + 4, 2 * j + 5], [0])
                    .is_zero_matrix
                )
            else:
                for i in range(2):
                    j = 1 - i
                    assert (f * V)[i, 3 * j : 3 * j + 3].is_zero_matrix
                    assert (
                        (W * g)
                        .extract([2 * j, 2 * j + 1, 2 * j + 4, 2 * j + 5], [i])
                        .is_zero_matrix
                    )

        G = F.subs(dict(zip([*A[:3], *C[:3]], [*mats[0][:3], *mats[1][:3]])))
        H = (a * r, a * p + c * q - c * r, a * t)
        check(
            G,
            left,
            right,
            (
                [(1, H), (0, H)]
                if nil
                else [
                    (0, (-c * q, -c * p, a * q - a * r - c * t)),
                    (1, (b * r, b * p + d * q - d * r, b * t)),
                ]
            ),
        )
        # Second diagonal block. B,D are multiples of L, A,C commute.
        data = dict(zip([*B[:3], *D[:3]], [*mats[0][:3], *mats[1][:3]]))
        data.update(dict(zip(C[:3], (u * A)[:3])))
        G = F.subs(data).subs({r: q, c: b})
        ix = list(range(8, 16)) + list(range(8))
        H = tuple((t if nil else q) * w for w in (b, -d, -a))
        check(
            G.extract(ix, ix),
            other,
            dual,
            [(0, H), (1, tuple(-z for z in H))] if not nil else [(0, H), (1, H)],
        )
    print(
        "PASS over Q: second determinant, asymmetric determinant and both commuting blocks."
    )


if __name__ == "__main__":
    verify()
