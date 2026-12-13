"""Three-direction cases. Rank loci on all five open charts over Q."""

from verify_long_site_projections import third, solve, e, f, zero, s, subprocess
from verify_long_site_obstructions import L


def compress(Y, v):
    cols = s.Matrix.vstack(*(Y.diff(i) for i in v)).rref()[1]
    Y = Y[:, cols]
    rows = s.Matrix.hstack(*(Y.diff(i) for i in v)).T.rref()[1]
    return Y[rows, :]


def chart(v, o, Y, values, pivots, expected):
    sub = (
        values
        if isinstance(values, dict)
        else dict(zip((v[11], v[4], v[12], v[7]), values))
    )
    sub = {k: b for k, b in sub.items() if b is not None}
    Z = Y.subs(sub)
    for i, j in pivots:
        assert Z[i, j].is_number and Z[i, j] != 0
        Z = (Z - Z[:, j] * Z[i, :] / Z[i, j]).expand()
        Z.row_del(i)
        Z.col_del(j)

    def sing(xs):
        return ",".join(str(z).replace("**", "^") for z in xs)

    Z = (256 * Z).expand()
    assert all(p.as_numer_denom()[1] == 1 for p in Z)
    vs = [i for i in v if i not in sub]
    src = [
        f"ring R=0,({sing(vs)}),dp;",
        "option(redSB);",
        f"ideal G=std(ideal({sing(o.subs(sub))}));dim(G);",
        f"matrix Z[{Z.rows}][{Z.cols}]={sing(Z)};Z=reduce(Z,G);",
    ]
    for k in range(1, len(expected)):
        src.append(f"dim(std(G+minor(Z,{k})));")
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
    assert out == list(map(str, expected)), proc
    print("PASS over Q:", values, len(pivots), out)


def prepare(ms):
    sol, _, _, _ = solve(ms)
    v, o, Y = third(ms)
    # Test the required coordinates on the entire first kernel, before removing
    # the common translation directions.
    vs, forms, full = third(ms, full=True)
    H = s.Matrix.hstack(*(s.Matrix(list(full)).diff(z) for z in vs)).col_join(
        s.Matrix.vstack(*(s.hessian(p, vs) for p in forms))
    )
    ix = H.rref()[1]
    assert [vs[i] for i in ix] == v
    coord = H[:, ix]
    alpha, beta = L[2].row(int(ms[2] == e)).subs(sol), L[3].col(1).subs(sol)
    allcoords = (coord.T * coord).inv() * coord.T * H * s.Matrix(vs)
    if ms[2] == e:
        assert [allcoords[i] for i in (11, 4, 12, 7)] == [*alpha, *beta]
    else:
        assert (
            [allcoords[12] - allcoords[14], allcoords[7]] == list(alpha) == list(beta)
        )
    Y = compress(Y, v)
    assert Y.shape == (17, 18)
    return v, o, Y


if __name__ == "__main__":
    v, o, Y = prepare([e, e, e, zero])
    chart(
        v,
        o,
        Y,
        [1, 0, None, 1],
        [(7, 1), (6, 1), (0, 1), (1, 12), (2, 9), (2, 0), (8, 10), (3, 10)],
        [7, -1, 2, 2, 5],
    )
    chart(
        v,
        o,
        Y,
        [1, 0, 1, 0],
        [(6, 17), (6, 1), (9, 11), (0, 2), (1, 12), (7, 3), (3, 0), (6, 10)],
        [6, 0, 2, 3, 4],
    )
    chart(
        v,
        o,
        Y,
        [0, 1, 0, 1],
        [(7, 17), (6, 3), (12, 14), (10, 11), (4, 13), (8, 5), (6, 5)],
        [6, 0, 1, 3, 3, 6],
    )

    v, o, Y = prepare([e, e, f, zero])
    chart(
        v,
        o,
        Y,
        {v[12]: v[14] + 1, v[7]: 0},
        [(6, 1), (2, 1), (0, 12), (9, 5), (9, 12), (3, 0), (7, 10), (2, 7)],
        [8, 1, 3, 4],
    )
    chart(
        v,
        o,
        Y,
        {v[12]: v[14], v[7]: 1},
        [(6, 13), (3, 2), (12, 14), (1, 12), (9, 12), (8, 7), (3, 9)],
        [8, 1, 2, 4, 5],
    )
