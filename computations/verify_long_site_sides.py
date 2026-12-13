"""Uniform ranks with all four corner variables zero."""

from verify_long_site_uniform import (
    a,
    t,
    s,
    inputs,
    run,
    sing,
    matrix,
    pairs,
    middle,
    corners,
    zero,
    unit,
    product,
)


def blocks(M):
    rows = {i for i in range(16) if any(M[i, :])}
    while rows:
        r = {next(iter(rows))}
        while True:
            c = {j for j in range(16) if any(M[i, j] for i in r)}
            rr = {i for i in range(16) if any(M[i, j] for j in c)}
            if r == rr:
                break
            r = rr
        rows -= r
        yield M.extract(sorted(r), sorted(c))


def keep(Y, idx):
    return Y.xreplace({z: 0 for i, z in enumerate(a) if i not in idx})


def weights(Y):
    u = s.symbols("r:16")
    v = s.symbols("c:16")
    wt = [
        (0, -1),
        (-1, 0),
        (1, -1),
        (2, -1),
        (0, 0),
        (-2, 1),
        (-2, 0),
        (-3, 1),
        (-4, 1),
        (-1, 0),
        (1, -1),
        (-3, 1),
        (-1, 0),
        (0, 0),
        (-2, 0),
    ]
    for k in range(2):
        eq = [
            u[i] - v[j] - wt[m][k]
            for i, j, m in product(range(16), range(16), range(15))
            if a[m] in Y[i, j].free_symbols
        ]
        assert s.linsolve(eq, u + v) != s.EmptySet


def ranks(Y):
    weights(Y)
    for ix in pairs:
        parts = list(blocks(keep(Y, ix)))
        assert len(parts) == 6
        for M in parts:
            H = s.Matrix(list(M)).jacobian([a[i] for i in ix])
            unit(H[H.T.rref()[1], :].det())
    for p, q in product(pairs[:2], pairs[2:]):
        i, j, k, l = [a[x] for x in p + q]
        src = [
            f"ring rr=0,({sing([i,j,k,l,t])},g),dp;option(redSB);ideal U=t*(t^2-1)*g-1;ideal V=ideal({i},{j})*ideal({k},{l});"
        ]
        parts = list(blocks(keep(Y, p + q)))
        assert sorted(B.shape for B in parts) == [(1, 4), (4, 1), (4, 6), (6, 4)]
        for M in parts:
            if min(M.shape) == 1:
                unit(s.Matrix(list(M)).jacobian([i, j, k, l]).det())
        big = [m for m in parts if min(m.shape) == 4]
        for name, M in zip(["A", "B"], big):
            src.append(matrix(name, (t**2 * M).expand()))
        for d1, d2 in [(1, 4), (2, 3), (3, 2), (4, 1), (2, 4), (3, 3), (4, 2)]:
            b = "+".join(
                ["U"]
                + [f"minor({z},{d+1})" for z, d in [("A", d1), ("B", d2)] if d < 4]
            )
            check = "size(reduce(V^4,G));" if d1 + d2 == 5 else "dim(G);"
            src.append(f"ideal G=std({b});{check}kill G;")
        run(src, [0] * 4 + [3] * 3)
    for ix, rank in [(middle, 8), (pairs[0] + pairs[2], 10)]:
        polys = []
        for vals in [[3, 7, 11, 13], [5, 17, 19, 23]]:
            H = keep(Y, ix).xreplace({a[i]: n for i, n in zip(ix, vals)})
            delta = H.extract(H.T.rref()[1], H.rref()[1])
            assert delta.shape == (rank, rank)
            polys.append(delta.det(method="domain-ge").cancel().as_numer_denom()[0])
        unit(s.gcd(*polys))
    print("PASS: four extremal groups, adjacent pairs and uniform minors")


def polar(D, R):
    R = keep(R, [*middle, *sum(pairs, [])])
    P = R.jacobian([a[i] for i in middle])
    zero((t + 1) * P.extract([1, 4], [0]) - (t - 2) * D.extract([1, 4], [0]))
    zero((t + 1) * P.extract([2, 8], [0]) - 3 * t * D.extract([2, 8], [0]))
    sub = dict.fromkeys([a[i] for i in [10, 11, 13, 14]], 0)
    zero(
        (t + 1) * P.extract([1, 4], [1]).xreplace(sub)
        - s.Matrix([-4 * a[7], 4 * t * a[2]])
    )
    zero(
        (t + 1) * P.extract([2, 8], [2]).xreplace(sub) - s.Matrix([4 * a[4], -4 * a[6]])
    )
    assert not (P.extract([1, 4], [1]).free_symbols & {a[13], a[14]})
    assert not (P.extract([2, 8], [2]).free_symbols & {a[10], a[11]})
    print("PASS: independent polar column for general middle coordinates")


if __name__ == "__main__":
    Y, D, R, _, _ = inputs()
    ranks(Y)
    polar(D, R)
