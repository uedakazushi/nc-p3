"""Component projections and third ranks. Exact arithmetic over Q."""

from verify_long_site_obstructions import (
    s,
    subprocess,
    coefficients,
    solve,
    e,
    f,
    zero,
    base,
    q,
    h,
    product,
)


def third(ms, full=False):
    sol, forms, J, (S, mixed, B) = solve(ms)
    vs = [z for z in base if z not in sol]
    W = s.Matrix.hstack(
        *(
            coefficients(B[i] * a * b, 3)
            for i in range(4)
            for a, b in product(h[i - 2], h[i - 1])
        )
    )
    Y = s.Matrix.hstack(
        coefficients(S, 3).jacobian(q), *(coefficients(z, 3) for z in mixed)
    )
    Y1 = (
        (s.Matrix.hstack(*W.T.nullspace()).T * Y * s.Matrix.hstack(*J.nullspace()))
        .subs(sol)
        .expand()
    )
    if full:
        return vs, forms, Y1
    H = s.Matrix.hstack(*[s.Matrix(list(Y1)).diff(z) for z in vs])
    R = H.col_join(s.Matrix.vstack(*[s.hessian(p, vs) for p in forms]))
    ii = R.rref()[1]
    drop = dict.fromkeys([v for i, v in enumerate(vs) if i not in ii], 0)
    Y2 = Y1.subs(drop)
    forms = forms.subs(drop)
    var = [vs[i] for i in ii]
    return var, forms, Y2


def dimensions(R, a, table):
    def sing(values):
        return ",".join(str(z).replace("**", "^") for z in values)

    src = [f"ring RR=0,({sing(a)}),dp;", f"matrix X[{R.rows}][{R.cols}]={sing(R)};"]
    for i in range(1, len(table) + 1):
        src.append(f"ideal A{i}=std(minor(X,{i}));dim(A{i});mult(A{i});")
    proc = subprocess.run(
        ["Singular", "-q"],
        input="\n".join(src + ["quit;"]),
        text=True,
        capture_output=True,
        check=True,
    )
    out = [
        z.strip()
        for z in proc.stdout.splitlines()
        if z.strip() and not z.startswith("//")
    ]
    assert out == [str(x) for row in table for x in row], proc
    print("PASS dimensions and degrees:", table)


def verify(ms, idx, table, samples):
    v, o, Y = third(ms)
    print("Remaining variables:", v)
    a = [v[i] for i in idx]
    b = [z for z in v if z not in a]
    K = o.jacobian(b)
    R = K.row_join((o - K * s.Matrix(b)).expand())
    assert R.free_symbols <= set(a)
    assert K.to_DM().rank() == R.to_DM().rank() == len(table)
    dimensions(R, a, table)
    for fixed, p, values, rk in samples:
        # Linear substitution on the projection variables. The free chart uses {}.
        sub = {v[i]: expr(v) for i, expr in fixed.items()}
        dim = len(a) - len(sub)
        assert set(sub) <= set(a) and not (R.xreplace(sub).free_symbols & set(sub))
        k0 = len(table) - len(sub)
        assert R.xreplace(sub).to_DM().rank() == k0
        if fixed:
            assert table[k0] == (dim, 1)
        point = dict(zip(a, p))
        point.update(zip(b, map(s.Rational, values)))
        assert set(point) == set(v)
        assert all(point[z] == s.sympify(w).xreplace(point) for z, w in sub.items())
        assert o.xreplace(point).is_zero_matrix and K.xreplace(point).rank() == k0
        assert Y.xreplace(point).to_DM().rank() == rk
        print("PASS projection rank, third rank:", k0, rk)


if __name__ == "__main__":
    verify(
        [e, e, f, f],
        [7, 9, 13, 14, 15],
        [(0, 1), (0, 6), (4, 1)],
        [
            (
                {},
                [10, 18, 27, 22, 6],
                [4, -162, -114, 21, -224, 12, 4, 18, 23, 3, 19],
                15,
            ),
            (
                {13: lambda v: 3 * v[7] + 2 * v[9] - v[14] + 2 * v[15]},
                [2, 20, 74, 16, 22],
                [18, 557, 976, 11, 15, 19, 30, 15, 12, 10, 8],
                16,
            ),
        ],
    )
    verify(
        [e, e, f, zero],
        [2, 7, 9, 12, 13, 14],
        [(0, 1), (0, 7), (3, 1), (3, 6), (5, 1)],
        [
            (
                {},
                [11, 31, 5, 13, 21, 2],
                [
                    "-59762/4433",
                    "-428/11",
                    "15271/403",
                    "6657/143",
                    "28973/403",
                    19,
                    2,
                    30,
                    17,
                ],
                15,
            ),
            (
                {14: lambda v: 2 * v[12]},
                [7, 2, 3, 14, 14, 28],
                ["-7/2", "-857/7", 29, 14, "39/7", 27, 19, 4, 31],
                17,
            ),
            (
                {i: lambda v: 0 for i in [7, 12, 14]},
                [19, 0, 13, 0, 8, 0],
                [18, 28, "277/7", "127/14", 14, 5, 18, 4, 19],
                12,
            ),
        ],
    )
    verify(
        [e, e, e, zero],
        [0, 1, 5, 6, 7, 12, 13],
        [(0, 1), (0, 8), (3, 1), (5, 5)],
        [
            (
                {},
                [11, 31, 5, 13, 21, 2, 3],
                [272, "808468/1373", "557150/1373", "-74981/1373", 19, 2, 30],
                15,
            )
        ],
    )
