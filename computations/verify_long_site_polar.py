"""The common polar direction, the proportionality locus and six witnesses."""

from verify_long_site_obstructions import s, solve, base, coefficients, q, h, e, product
from verify_long_site_ratio import inputs, corners, sing, run
from verify_long_site_orthogonal_ranks import matrix


def setup(t):
    sol, forms, J, (S, mixed, B) = solve([e, e, e, t * e])
    vs = [z for z in base if z not in sol]
    mons = [B[i] * a * b for i in range(4) for a, b in product(h[i - 2], h[i - 1])]
    W = s.Matrix.hstack(*(coefficients(v, 3) for v in mons))
    Y = s.Matrix.hstack(
        coefficients(S, 3).jacobian(q), *(coefficients(z, 3) for z in mixed)
    )
    K = s.Matrix.hstack(*J.nullspace())
    Y1 = (s.Matrix.hstack(*W.T.nullspace()).T * Y * K).subs(sol).expand()
    C = s.Matrix.hstack(*(coefficients(v, 4) for v in mons))
    D = (C * s.Matrix.hstack(*W.nullspace())).subs(sol).expand()
    H = s.Matrix(list(Y1)).jacobian(vs)
    assert len(vs) == 24 and H.rank() == H.col_join(D.jacobian(vs)).rank() == 15
    z = s.zeros(40, 1)
    for i, b in zip(
        [0, 6, 12, 18, 24, 26, 28, 30, 32, 36],
        [t, 1, t, t, 1 - t, -2 * t * t, t * t - t, -2, t + 1, t + 1],
    ):
        z[i] = b
    z = z / (t + 1)
    assert (J * z).applyfunc(s.cancel).is_zero_matrix
    ix = W.rref()[1]
    iy = W.T.rref()[1]
    w = -W.extract(iy, ix).inv() * (Y * z)[iy, :]
    assert ((W[:, ix] * w + Y * z).subs(sol)).applyfunc(s.cancel).is_zero_matrix
    P = s.Matrix.hstack(*[s.hessian(l, q) * z[:24, :] for l in coefficients(S, 4)]).T
    assert (P * K[:24, :]).applyfunc(s.cancel).is_zero_matrix
    print(
        "PASS: translation rank, common direction and polar identity at", t, flush=True
    )
    if t != 1:
        return
    c2 = coefficients(S, 2).xreplace(dict.fromkeys(q, 0))
    I = J.rref()[1]
    L = J.T.rref()[1]
    x = -J.extract(L, I).inv() * c2[L, :]
    b = s.zeros(40, 1)
    for i, j in zip(I, x):
        b[i] = j
    R = (P * b[:24, :] + C[:, ix] * w).subs(sol).expand()
    U = s.Matrix.hstack(*H.nullspace())
    F = (R.jacobian(vs) * U).expand()
    assert D[1] != 0 and all(
        (D[1] * F[i, j] - D[i] * F[1, j]).expand() == 0
        for i in range(16)
        for j in range(9)
    )
    a, o, M, var = inputs()
    assert [vs[i] for i in H.rref()[1]] == var
    sub = dict.fromkeys(set(vs) - set(var), 0)
    sub.update(dict(zip(var, a)))
    return (
        a,
        o,
        M,
        D.xreplace(sub),
        R.xreplace(sub),
        (sol, vs, var, S, J, W, Y, c2, mixed + mons),
    )


def charts(a, o, Y, D, R):
    vals = list(o) + [
        (x * y - u * v).expand()
        for i, (x, v) in enumerate(zip(R, D))
        for y, u in zip(D[:i], R[:i])
    ]
    run([f"ring rr=0,({sing(a)}),dp;ideal G={sing(vals)};dim(std(G));"], [7])
    for idx, piv in zip(
        corners,
        [
            [(15, 15), (6, 8), (13, 10), (10, 5), (7, 8), (10, 5)],
            [(15, 13), (0, 7), (10, 4), (0, 8), (9, 8), (8, 5)],
            [(1, 14), (2, 0), (2, 12), (7, 0), (2, 2), (1, 8)],
            [(3, 2), (7, 13), (3, 13), (10, 1), (5, 1), (3, 2)],
        ],
    ):
        sub = {a[idx]: 1}
        M = Y.xreplace(sub)
        for i, j in piv:
            assert M[i, j].is_number and M[i, j] != 0
            M = (M - M[:, j] * M[i, :] / M[i, j]).expand()
            M.row_del(i)
            M.col_del(j)
        v = [x for x in a if x not in sub]
        b = [x.xreplace(sub) for x in vals]
        src = [
            f"ring rr=0,({sing(v)}),dp;ideal A={sing(b)};option(redSB);ideal G=std(A);",
            matrix("M", M),
            matrix("B", M[:5, :5]),
            "M=reduce(M,G);B=reduce(B,G);",
            "dim(std(G+minor(M,1)));dim(std(G+minor(M,2)));dim(std(G+minor(B,3)))<=5;",
        ]
        run(src, [1, 2, 1])


def components(a, o, Y, D, R, data):
    sol, vs, var, S, J, W, Y0, c2, mon = data
    for c in [
        [0, 3, 2, 10],
        [5, 8, 7, 11],
        [3, 5, 4, 13],
        [0, 8, 6, 14],
        corners + [2, 7, 10, 11, 9],
        corners + [4, 6, 13, 14, 12],
    ]:
        r = 10 if len(c) == 4 else 6
        sub = {a[i]: 0 for i in c}
        (F,) = [x for x in o.xreplace(sub) if x != 0]
        assert s.hessian(F, a).rank() == 4
        j = a[6] if a[6] in F.free_symbols else a[7]
        sub[j] = s.solve(F, j)[0]
        axis = a[13] if j == a[6] else a[10]
        chart = Y.xreplace(sub).subs(axis, 1)
        assert len(chart.to_DM().rref(method="FF")[1]) == r
        z = {v: i * i + 3 for i, v in enumerate(a) if v not in sub}
        z.update({w: s.sympify(y).xreplace(z) for w, y in sub.items()})
        assert o.xreplace(z).is_zero_matrix and Y.xreplace(z).rank() == r
        u = dict.fromkeys(vs, 0)
        u.update({v: z[j] for v, j in zip(var, a)})
        u.update({v: t.xreplace(u) for v, t in sol.items()})
        M = J.row_join(s.zeros(24, 16)).col_join(Y0.xreplace(u).row_join(W))
        rhs = -c2.xreplace(u).col_join(s.zeros(32, 1))
        ans = M.gauss_jordan_solve(rhs)[0]
        ans = ans.xreplace(dict.fromkeys(ans.free_symbols, 0))
        if r == 6:
            ans += sum(
                ((i * i + 2) * b for i, b in enumerate(M.nullspace())), s.zeros(56, 1)
            )
        assert M.rank() == 36 + r and M * ans == rhs
        val = S.xreplace(u).xreplace(dict(zip(q, ans))) + sum(
            g.xreplace(u) * b for g, b in zip(mon, ans[24:])
        )
        assert all(coefficients(val, i).is_zero_matrix for i in range(4))
        residual = coefficients(val, 4)
        B = D.xreplace(z)
        if r == 10:
            B = B.row_join(R.xreplace(z))
        assert B.row_join(residual).rank() == B.cols + 1
        print(
            "PASS: component", c, "rank", r, "obstruction rank", B.cols + 1, flush=True
        )


if __name__ == "__main__":
    setup(s.Symbol("t", nonzero=True))
    args = setup(s.S.One)
    components(*args)
    charts(*args[:-1])
