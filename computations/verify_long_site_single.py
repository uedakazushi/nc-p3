"""Single orthogonality. Small ranks, four components and fourth-layer witnesses."""

from itertools import product
from verify_long_site_slice import inputs, ms, s
from verify_long_site_orthogonal import sing, run
from verify_long_site_obstructions import solve, base, coefficients, q, h

N, Z, P = [0, 6, 7, 13], [1, 3, 8, 9, 10, 11, 14], [2, 4, 5, 12]
U = [[7, 8, 13, 15], [0, 3, 4, 5, 6, 9, 11, 14], [1, 2, 10, 12]]
V = [[1, 5, 8, 13], [0, 2, 4, 7, 10, 11, 12, 14], [3, 6, 9, 15]]


def small(a, o, Y):
    for i, j in product(range(3), repeat=2):
        symbols = Y.extract(U[i], V[j]).free_symbols
        w = i - j + 1
        assert symbols <= ({a[t] for t in [N, Z, P][w]} if 0 <= w <= 2 else set())
    for A, indices in [
        (N, [(0, 1), (1, 2)]),
        (P, [(1, 0), (2, 1)]),
        (Z, [(0, 0), (1, 1), (2, 2)]),
    ]:
        restricted = o.xreplace({z: 0 for i, z in enumerate(a) if i not in A})
        src = [f"ring R=0,({sing(a[i] for i in A)}),dp;ideal J={sing(restricted)};"]
        for j, (r, c) in enumerate(indices):
            B = Y.extract(U[r], V[c])
            assert B.to_DM().rank() <= 4
            src.append(f"matrix M{j}[{B.rows}][{B.cols}]={sing(B)};")
            for i in range(5):
                src.append(
                    f"ideal I{j}{i}=" + ("0;" if i == 4 else f"std(minor(M{j},{i+1}));")
                )
        exp = []
        for vv in product(range(5), repeat=len(indices)):
            if sum(vv) > 5:
                continue
            cap = 0 if A != Z or sum(vv) < 4 else 2
            src.append(
                "int d"
                + "".join(map(str, vv))
                + "=dim(std(J+"
                + "+".join(f"I{j}{b}" for j, b in enumerate(vv))
                + "));"
            )
            src.append("d" + "".join(map(str, vv)) + f"<={cap};")
            exp.append(1)
        run(src, exp)


def components(a, o, Y):
    cases = [
        dict.fromkeys([a[i] for i in c], s.S.Zero)
        for c in [N, P, [4, 6, 9, 14], [9, 14]]
    ]
    cases[-1].update({a[12]: a[4], a[13]: a[6]})
    for v, sub in zip([3, 3, 7, 0], cases):
        (F,) = [t for t in o.xreplace(sub).expand() if t]
        assert s.hessian(F, a).rank() == 4
        sub[a[v]] = s.solve(F, a[v])[0]
        assert Y.xreplace(sub).to_DM().rank() == 10
        assert all(t.cancel() == 0 for t in o.xreplace(sub))
        z = {w: 2 + i * i for i, w in enumerate(a) if w not in sub}
        z.update({w: t.xreplace(z) for w, t in sub.items()})
        assert Y.xreplace(z).rank() == 10 and o.xreplace(z).is_zero_matrix
        yield z


def last(a, o, Y, var):
    sol, forms, J, (S, mixed, B) = solve(ms)
    vs = [z for z in base if z not in sol]
    assert len(vs) == 24 and len(var) == 15
    mon = [B[i] * t * z for i in range(4) for t, z in product(h[i - 2], h[i - 1])]
    W = s.Matrix.hstack(*(coefficients(u, 3) for u in mon))
    Y0 = s.Matrix.hstack(
        coefficients(S, 3).jacobian(q), *(coefficients(z, 3) for z in mixed)
    )
    # At rank zero even the last W direction vanishes, before removing translations.
    third = (
        (s.Matrix.hstack(*W.T.nullspace()).T * Y0 * s.Matrix.hstack(*J.nullspace()))
        .subs(sol)
        .expand()
    )
    H = s.Matrix(list(third)).jacobian(vs)
    D0 = (
        (
            s.Matrix.hstack(*(coefficients(g, 4) for g in mon))
            * s.Matrix.hstack(*W.nullspace())
        )
        .subs(sol)
        .expand()
    )
    assert H.rank() == H.col_join(D0.jacobian(vs)).rank() == 15
    c2 = coefficients(S, 2).xreplace(dict.fromkeys(q, 0))
    for z in components(a, o, Y):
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
        w = coefficients(val, 4)
        D = s.Matrix.hstack(
            *(coefficients(g.xreplace(u), 4) for g in mon)
        ) * s.Matrix.hstack(*W.nullspace())
        assert D.rank() == 1 and D.row_join(w).rank() == 2
        print("PASS: rank ten quadric, first three layers, fourth obstruction.")


if __name__ == "__main__":
    args = inputs()
    small(*args[:3])
    last(*args)
