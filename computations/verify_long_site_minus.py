"""The ratio minus one. Section of both branches by the first linear factor."""

from verify_long_site_slice import (
    verify,
    compile_cpp,
    TemporaryDirectory,
    third,
    compress,
)
from verify_long_site_ratio import small
from verify_long_site_obstructions import s, solve, base, coefficients, q, h, e, product

ms = [e, e, e, -e]


def inputs():
    v, o, Y = third(ms)
    a = s.symbols("a:17")
    assert len(v) == 17
    rename = dict(zip(v, a))
    o = o.xreplace(rename)
    assert (o[2] - (a[1] - a[3]) * (a[0] - a[1] + a[14] - a[3])).expand() == 0
    o = o[:2, :]
    A = a[2] * a[7] - a[5] * a[10]
    assert (o[0] - A + a[12] * a[9] + a[13] * a[4] - a[12] * a[13]).expand() == 0
    assert (o[1] + A - a[15] * a[8] + a[16] * a[6]).expand() == 0
    Y = Y.xreplace(rename).subs(a[1], a[3])
    assert not Y.has(a[0])
    Y = compress(Y, a[2:])
    assert Y.shape == (16, 16) and (Y.free_symbols | o.free_symbols) == set(a[2:])
    return a, o, Y, v


def witnesses(a, o, Y, var):
    sol, forms, J, (S, mixed, B) = solve(ms)
    vs = [v for v in base if v not in sol]
    mon = [B[i] * t * z for i in range(4) for t, z in product(h[i - 2], h[i - 1])]
    W = s.Matrix.hstack(*(coefficients(z, 3) for z in mon))
    Y0 = s.Matrix.hstack(
        coefficients(S, 3).jacobian(q), *(coefficients(z, 3) for z in mixed)
    )
    c2 = coefficients(S, 2).xreplace(dict.fromkeys(q, 0))
    D = (
        (
            s.Matrix.hstack(*(coefficients(z, 4) for z in mon))
            * s.Matrix.hstack(*W.nullspace())
        )
        .subs(sol)
        .expand()
    )
    K = s.Matrix.hstack(*J.nullspace())
    E = s.Matrix.hstack(*W.T.nullspace()).T
    H = s.Matrix(list((E * Y0 * K).subs(sol).expand())).jacobian(vs)
    assert len(vs) == 25 and H.rank() == H.col_join(D.jacobian(vs)).rank() == 16
    for c in [[2, 5, 4, 12], [7, 10, 9, 13], [5, 7, 6, 15], [2, 10, 8, 16]]:
        sub = {a[i]: 0 for i in c}
        (F,) = [x for x in o.xreplace(sub) if x != 0]
        assert s.hessian(F, a).rank() == 4
        j, axis = (a[8], a[15]) if a[8] in F.free_symbols else (a[9], a[12])
        sub[j] = s.solve(F, j)[0]
        chart = Y.xreplace(sub).subs(axis, 1)
        assert len(chart.to_DM().rref(method="FF")[1]) == 10
        z = {v: i * i + 3 for i, v in enumerate(a) if v not in sub}
        z[a[1]] = z[a[3]]
        z[a[0]] = 2 * z[a[3]] - z[a[14]]
        z.update({w: s.sympify(y).xreplace(z) for w, y in sub.items()})
        assert Y.xreplace(z).rank() == 10 and o.xreplace(z).is_zero_matrix
        u = dict.fromkeys(vs, 0)
        u.update({v: z[j] for v, j in zip(var, a)})
        u.update({v: t.xreplace(u) for v, t in sol.items()})
        M = J.row_join(s.zeros(24, 16)).col_join(Y0.xreplace(u).row_join(W))
        rhs = -c2.xreplace(u).col_join(s.zeros(32, 1))
        ans = M.gauss_jordan_solve(rhs)[0]
        ans = ans.xreplace(dict.fromkeys(ans.free_symbols, 0))
        assert M.rank() == 46 and M * ans == rhs
        val = S.xreplace(u).xreplace(dict(zip(q, ans))) + sum(
            g.xreplace(u) * b for g, b in zip(mixed + mon, ans[24:])
        )
        assert all(coefficients(val, i).is_zero_matrix for i in range(4))
        residual = coefficients(val, 4)
        assert D.xreplace(u).row_join(residual).rank() == 2
        print("PASS: both factors zero, rank ten, obstruction rank two", c, flush=True)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--upper", action="store_true",
                        help="r >= 10 only on the full base, use verify_long_site_square.py for lower ranks")
    args = parser.parse_args()
    a, o, Y, v = inputs()
    small(a[2:], Y)
    witnesses(a, o, Y, v)
    with TemporaryDirectory() as tmp:
        exe = compile_cpp(tmp)
        for r in range(12, 9 if args.upper else 5, -1):
            verify(exe, a[2:], o, Y, r, 16 - r, 8 if r == 10 else 0)
