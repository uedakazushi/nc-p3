"""The doubly orthogonal base. Normal-coordinate weights and plane restrictions."""

from verify_long_site_three_open import compress
from verify_long_site_projections import third, solve, e, f, s, subprocess
from verify_long_site_obstructions import L, T, Q, h, x

ms = [e, e, f, f]
groups = [[0, 3, 8, 15], [1, 2, 4, 6, 7, 11, 13, 16], [5, 9, 12, 14], [10]]
columns = [[6, 10, 14, 15], [1, 3, 4, 8, 9, 11, 12, 13], [0, 2, 5], [7]]
parts = [[7, 9, 13, 14, 15], [1, 2, 4, 5, 6, 8, 11], [0, 3, 10, 12]]


def inputs():
    vs, forms, F = third(ms, full=True)
    H = s.Matrix.hstack(*(s.Matrix(list(F)).diff(z) for z in vs)).col_join(
        s.Matrix.vstack(*(s.hessian(p, vs) for p in forms))
    )
    ii = H.rref()[1]
    W = H[:, ii]
    coord = (W.T * W).inv() * W.T * H * s.Matrix(vs)
    assert (
        W * coord == H * s.Matrix(vs)
        or (W * coord - H * s.Matrix(vs)).expand().is_zero_matrix
    )
    a = s.symbols("a:16")
    vals = dict.fromkeys(vs, 0)
    vals.update(dict(zip([vs[i] for i in ii], a)))
    Y = compress(F.xreplace(vals), a)
    assert Y.shape == (17, 16)
    for i, I in enumerate(groups):
        for j, J in enumerate(columns):
            d = i - (j if j < 3 else -1)
            allowed = {a[idx] for idx in parts[d]} if 0 <= d < 3 else set()
            assert Y.extract(I, J).free_symbols <= allowed
    return a, forms.xreplace(vals), Y, coord


def sing(vals):
    return ",".join(str(z).replace("**", "^") for z in vals)


def run(src, expected):
    p = subprocess.run(
        ["Singular", "-q"],
        input="\n".join(src + ["quit;"]),
        text=True,
        capture_output=True,
        check=True,
    )
    out = [
        z.strip() for z in p.stdout.splitlines() if z.strip() and not z.startswith("//")
    ]
    assert out == list(map(str, expected)), p
    print("PASS over Q:", out)


def restriction(a, forms, Y, coord):
    sol, _, _, (S, _, B) = solve(ms)
    n = [f, f, e, e]
    sub = {z: w for i in range(4) for z, w in zip(h[i], n[i])}
    q = [n[i - 1].dot(Q[i].xreplace(sub) * n[(i + 1) % 4]) for i in range(4)]
    kill = dict.fromkeys([coord[i] for i in parts[0]], s.S.Zero)
    assert all(z.is_Symbol for z in kill)
    assert all(b.subs(sol).xreplace(kill).xreplace(sub).expand() == 0 for b in B)
    assert all(
        n[i - 1].dot(T[i] * n[(i + 1) % 4]).subs(sol).xreplace(kill).expand() == 0
        for i in range(4)
    )
    poly = S.subs(sol).xreplace(kill).xreplace(sub).expand()
    w = [
        -a[4] + a[6] - 2 * a[8],
        -a[5] + 2 * a[11],
        -a[1] + a[2] + a[4] - a[5] - a[6] - 2 * a[8] - 2 * a[11],
        -a[1] + a[2],
    ]
    for i in range(4):
        assert poly.coeff(x[i]).coeff(x[i - 1]) == q[(i + 1) % 4] - q[(i + 2) % 4]
        rem = (
            poly.coeff(x[i])
            .xreplace(dict.fromkeys(x, 0))
            .xreplace(dict.fromkeys(q, q[0]))
        )
        assert (rem - q[0] * w[i].xreplace(dict(zip(a, coord)))).expand() == 0
    sub = dict.fromkeys([a[i] for i in parts[0]], s.S.Zero)
    sub.update({a[1]: a[2], a[4]: 2 * a[11] + a[6], a[5]: 2 * a[11], a[8]: -a[11]})
    assert s.Matrix(w).jacobian(a).rank() == 4 and all(
        z.xreplace(sub).expand() == 0 for z in w
    )
    R = Y.xreplace(sub)
    for idx, expect in [
        ([2, 6, 11], [0, 0, 0, 0, 1, 1, 2]),
        (parts[2], [0, 0, 0, 0, 3, 3, 4]),
    ]:
        v = [a[i] for i in idx]
        M = compress(R.xreplace(dict.fromkeys(set(a) - set(v), 0)), v)
        run(
            [f"ring RR=0,({sing(v)}),dp;", f"matrix M[{M.rows}][{M.cols}]={sing(M)};"]
            + [f"dim(std(minor(M,{i})));" for i in range(1, 8)],
            expect,
        )


if __name__ == "__main__":
    restriction(*inputs())
