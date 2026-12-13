"""Weighted initial systems for the nonzero-corner chart over Q[t,1/(t^3-t)]."""

from verify_long_site_uniform import (
    a,
    t,
    s,
    inputs,
    run,
    sing,
    matrix,
    zero,
    unit,
    product,
)

near = [2, 10, 6, 14]
far = [4, 7, 11, 13]
side = [3, 8] + far
wt = [0, 2, 1, 2, 3, 4, 1, 3, 2, 2, 1, 3, 2, 3, 1]
kill = dict.fromkeys([a[i] for i in near], s.S.Zero)


def check_weights(M):
    u = s.symbols("r:10")
    v = s.symbols("c:10")
    eq = []
    for i, j in product(range(10), repeat=2):
        if M[i, j] == 0:
            continue
        for m in s.Poly(M[i, j], *a).monoms():
            eq.append(u[i] - v[j] - sum(w * n for w, n in zip(wt, m)))
    assert s.linsolve(eq, u + v) != s.EmptySet


def chart(Y, D, R, F, G):
    sub = {a[0]: 1, a[5]: s.solve(F.subs(a[0], 1), a[5])[0]}
    M = Y.xreplace(sub)
    for i, j in [(15, 15), (6, 8), (13, 10), (10, 5), (7, 8), (10, 5)]:
        unit(M[i, j])
        M = (M - M[:, j] * M[i, :] / M[i, j]).expand()
        M.row_del(i)
        M.col_del(j)
    check_weights(M)
    assert (
        s.cancel(
            t * G.xreplace(sub)
            - (
                -a[10] * a[11] * t**2
                - a[10] * a[7] * t
                + a[11] * a[2] * t**2
                - a[13] * a[6]
                + a[14] * a[4]
            )
        )
        == 0
    )
    W = ((t + 1) * (R * D[12] - D * R[12]) / 2).xreplace(sub).applyfunc(s.cancel)
    for z in W:
        assert (
            len({sum(w * n for w, n in zip(wt, m)) for m in s.Poly(z, *a).monoms()})
            <= 1
        )
    B = W.xreplace(kill)
    zero(
        B.extract([4, 8, 13, 14], [0])
        - s.Matrix(
            [
                -t * a[4],
                t**2 * (a[11] * t + a[7]),
                t**2 * (a[11] * t - a[11] + a[7]),
                t * (a[13] * t - a[4]),
            ]
        )
    )
    zero(
        B.extract([6, 9], [0])
        - s.Matrix([-2 * a[3] * a[9] * t**2, 2 * a[12] * a[8] * t])
    )
    eq = [W[i] for i in (4, 8, 13, 14)]
    var = [a[i] for i in far]
    unit(s.Matrix(eq).jacobian(var).det())
    sol = s.solve(eq, var, dict=True)[0]
    assert (
        s.cancel(
            W[5].subs(sol)
            - (a[2] * t - a[10])
            * (
                a[1] * a[14] * t**2
                - a[10] * a[14] * a[6]
                - 2 * a[12] * a[6] * t
                + a[14] ** 2 * a[2] * t
            )
        )
        == 0
    )
    print(
        "PASS: six unit pivots, weights and highest forms of the polar conditions",
        flush=True,
    )
    return M.xreplace(kill)


def bounds(Z):
    I = [0, 1, 3, 4, 7]
    J = [0, 1, 2, 4, 5]
    L = [2, 5, 6, 8, 9]
    K = [3, 6, 7, 8, 9]
    assert Z.extract(I, K).is_zero_matrix
    A, B = Z.extract(I, J), Z.extract(L, K)
    src = [
        f"ring rr=0,({sing([a[i] for i in side])},t,g),dp;option(redSB);ideal U=g*t*(t^2-1)-1;"
    ]
    for name, M in [("A", A), ("B", B)]:
        assert M.to_DM().rank() == 4
        src.append(matrix(name, (M * t**2).expand()))
        for j in range(5):
            src.append(f"ideal {name}{j}=std(minor({name},{j+1}));")
    src += [
        "ideal V=a3,a8,a4,a7,a11,a13;",
        "ideal Q=a13,a11,a4,a7,a3*a8;",
        "ideal L=intersect(Q,ideal(a3,a8,a11,a7,a4-t*a13),ideal(a3,a8,a4,a13,a7+(t-1)*a11));",
        "ideal H=intersect(Q,ideal(a3,a8,a11,a7,a4),ideal(a3,a8,a4,a13,a7+t*a11));",
        "ideal P=intersect(ideal(a13,a11,a7),ideal(a13,a11,a4),ideal(a13,a4,a3),ideal(a11,a7,a8));",
    ]
    tests = [
        (0, 4, "V"),
        (4, 0, "V"),
        (1, 1, "Q"),
        (1, 2, "L"),
        (2, 1, "H"),
        (2, 3, "P"),
        (3, 2, "P"),
    ]
    for i, j, name in tests:
        src.append(f'size(reduce({name}^{5 if name=="Q" else 4},std(U+A{i}+B{j})));')
    for i, j in [(1, 4), (4, 1), (2, 4), (4, 2), (3, 3)]:
        src.append(f"dim(std(U+A{i}+B{j}));")
    run(src, [0] * len(tests) + [3, 3, 4, 4, 4])
    mid = Z.xreplace({a[i]: 0 for i in side})
    expected = s.zeros(10)
    expected[5, 4] = 4 * a[12] * a[9] / t
    expected[8, 1] = -expected[5, 4]
    expected[6, 5] = a[1] - 2 * a[12]
    expected[9, 2] = -a[1] + 2 * a[9] / t
    zero(mid - expected)
    for j in (3, 8):
        X = Z.xreplace({a[i]: 0 for i in side if i != j})
        rows, cols = ([0, 9], [5, 7]) if j == 3 else ([3, 6], [2, 6])
        d = X.extract(rows, cols).det()
        unit(d / a[j] ** 2)
        unit(X.extract(rows + [5], cols + [4]).det() / (d * a[12] * a[9]))
    print("PASS: central ranks and two axes")


if __name__ == "__main__":
    bounds(chart(*inputs()))
