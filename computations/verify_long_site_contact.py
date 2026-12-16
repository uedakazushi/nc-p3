"""Single orthogonality via orders of the sextic, with two small boundary slices."""

from functools import reduce, lru_cache
from itertools import product, combinations_with_replacement
from math import comb
import numpy as np
from flint import fmpz_mpoly_ctx, fmpq_mpoly_ctx, fmpq, nmod_mat
from verify_long_site_single import inputs, components, s

x = s.symbols("x:15")
c = s.Symbol("c")
names = (*x, c)
order = [0, 3, 12] + [i for i in range(16) if i not in [0, 3, 12]]
V = tuple(names[i] for i in order)
L = [
    -x[0] * x[4]
    - x[12] * x[7]
    + x[13] * x[5]
    + x[2] * x[6]
    + x[4] * x[7]
    - x[5] * x[6],
    x[3] * x[9] - x[9] ** 2 - 2 * x[8] * x[14] - c,
    x[4] * x[13] - x[6] * x[12] - c,
]
ring = fmpz_mpoly_ctx.get(tuple(map(str, V)))


def convert(f):
    return ring.from_dict({m: int(b) for m, b in s.Poly(f, *V, domain=s.ZZ).terms()})


relations = list(map(convert, L))


def normal(f):
    # Pairwise coprime initial terms, but the last relation can bring back x4.
    while True:
        old = f
        for g in relations:
            f = f % g
        if old == f:
            return f


def sextic(a, o, Y):
    mp = dict(zip(a, x))
    mp[a[9]] = x[9] + x[14]
    assert (o[0].xreplace(mp) - L[1] + L[2]).expand() == 0
    assert (o[1].xreplace(mp) - L[0]).expand() == 0
    H = [[convert(f.xreplace(mp)) for f in row] for row in Y.tolist()]
    sizes = [sum(map(bool, row)) for row in H[:14]]
    inv = sum(t > u for i, t in enumerate(sizes) for u in sizes[i + 1 :])
    H[:14] = sorted(H[:14], key=lambda row: sum(map(bool, row)))

    @lru_cache(None)
    def det(mask):
        if not mask:
            return ring.constant(1)
        k = mask.bit_count()
        w = ring.constant(0)
        for j, i in enumerate(i for i in range(16) if mask >> i & 1):
            if b := H[k - 1][i]:
                w += (-1) ** (k + j + 1) * b * det(mask ^ (1 << i))
        return normal(w)

    X = ring.gen(V.index(x[1]))
    C = ring.gen(V.index(c))
    W = det(65535) * (-1) ** inv / (-64 * C**2)

    def coeff(j):
        f = W
        for k in range(j):
            f = f.derivative("x1") / (k + 1)
        return f.subs({"x1": 0})

    B = coeff(3) / (2 * C**2)
    D = normal(coeff(2) - B * B) / (2 * C**2)
    R = C**2 * X**2 + B * X + D
    assert normal(R * R) == W
    assert all(sum(m) + m[V.index(c)] == 6 for m in R.monoms())
    for i, j, t in [(1, 1, 2), (1, 10, -1), (10, 10, 0)]:
        assert R.derivative(str(x[i])).derivative(str(x[j])) == t * C**2
    print("PASS: sextic and Hessian", len(R), flush=True)
    for row in H[14:]:
        for j in (14, 15):
            cols = [*range(14), j]
            mask = sum(1 << i for i in cols)
            F = normal(
                sum(
                    (-1) ** i * row[t] * det(mask ^ (1 << t))
                    for i, t in enumerate(cols)
                )
            )
            for k in reversed(range(2, F.degrees()[V.index(x[1])] + 1)):
                g = F
                for i in range(k):
                    g = g.derivative("x1") / (i + 1)
                F = normal(F - g.subs({"x1": 0}) / (C**2) * R * X ** (k - 2))
            assert not F
    det.cache_clear()
    print("PASS: four bordered minors", flush=True)
    return R


def crossing(a, Y, R):
    C = ring.gen(V.index(c))
    z = [ring.gen(V.index(t)) for t in x]
    cen = [1, 10, 11]
    H = [[R.derivative(str(x[i])).derivative(str(x[j])) for j in cen] for i in cen]
    h = 2 * C * z[4] * (z[13] - z[6])
    assert H == [[2 * C**2, -(C**2), -2 * C**2], [-(C**2), 0, h], [-2 * C**2, h, 0]]
    p, q, r, t, u, v, j, k, l, m, h, i = s.symbols("p q r t u v j k l m h i")
    var = [p, q, r, t, u, v, j, k, l, m, h, i]
    K = fmpq_mpoly_ctx.get(tuple(map(str, var)))
    mp = {
        x[4]: p * r,
        x[6]: p * t,
        x[12]: q * r,
        x[13]: q * t,
        x[5]: p * u + j * r,
        x[7]: p * v + j * t,
        x[2]: (p - q) * u + (j - k) * r,
        x[0]: (p - q) * v + (j - k) * t,
        x[9]: l * h,
        x[8]: l * i / 2,
        x[14]: m * h,
        x[3]: m * i + l * h,
    }
    assert all(f.subs(c, 0).xreplace(mp).expand() == 0 for f in L)

    def conv(f):
        return K.from_dict({w: fmpq(str(b)) for w, b in s.Poly(f, *var).terms()})

    bs = [conv(mp.get(w, 0)) for w in V]

    def ev(f):
        return sum(
            (
                int(b) * s.prod(y**e for y, e in zip(bs, w) if e)
                for w, b in f.to_dict().items()
            ),
            K.constant(0),
        )

    forms = [ev(R)] + [ev(R.derivative(str(x[i]))) for i in cen]
    assert forms[1] and reduce(lambda g, b: g.gcd(b), forms).is_constant()
    test = [
        -12,
        s.Rational(-998443, 40),
        -10,
        263,
        8,
        44,
        10,
        54,
        65,
        120,
        3,
        2,
        12,
        15,
        132,
    ]
    pt = dict(zip(x, test))
    assert all(f.subs(c, 0).xreplace(pt) == 0 for f in L)
    assert not sum(
        int(b) * s.prod(pt.get(t, 0) ** n for t, n in zip(V, w))
        for w, b in R.to_dict().items()
    )
    test[9] += test[14]
    assert Y.xreplace(dict(zip(a, test)))[:14, :14].rank() == 14
    for zero in [[4, 6, 12, 13], [3, 8, 9, 14]]:
        vals = {v: s.Integer(0 if n in zero else n * n + 2) for n, v in enumerate(a)}
        if zero[0] == 4:
            vals[a[3]] = (
                vals[a[9]]
                - vals[a[14]]
                + 2 * vals[a[8]] * vals[a[14]] / (vals[a[9]] - vals[a[14]])
            )
        else:
            vals[a[13]] = vals[a[6]] * vals[a[12]] / vals[a[4]]
            vals[a[0]] = (
                L[0].xreplace(
                    dict(zip(x, [vals[v] if n else 0 for n, v in enumerate(a)]))
                )
                / vals[a[4]]
            )
        sub = dict(zip(x, [vals[v] for v in a]))
        sub[x[9]] -= sub[x[14]]
        assert all(f.subs(c, 0).xreplace(sub) == 0 for f in L)
        assert Y.xreplace(vals).rank() == 14
    print("PASS: primitive restriction and three rank fourteen witnesses", flush=True)


def chart(R, A, B):
    # For elimination use x3-x9, x5-x2, x7-x0 in place of x3,x2,x0.
    sub = {4: (13, 0), 6: (12, 2), 12: (6, 7), 13: (4, 5)}
    sol = {x[A]: s.Integer(1), x[B]: s.Integer(1)}
    forms = [
        f.subs({x[3]: x[3] + x[9], x[2]: x[5] - x[2], x[0]: x[7] - x[0]})
        .xreplace(sol)
        .expand()
        for f in L
    ]
    for j, b in [(2, sub[A][0]), (0, sub[A][1]), (1, {3: 9, 9: 3, 8: 14, 14: 8}[B])]:
        expr = forms[j].xreplace(sol).expand()
        t = expr.diff(x[b])
        assert t.is_number and t
        sol[x[b]] = -expr.subs(x[b], 0) / t
    vr = [z for z in V if z not in sol]
    ff = {z: sol.get(z, z) for z in V}
    ff[x[3]] += ff[x[9]]
    ff[x[2]] = ff[x[5]] - ff[x[2]]
    ff[x[0]] = ff[x[7]] - ff[x[0]]
    assert len(vr) == 11 and all(f.xreplace(ff).expand() == 0 for f in L)
    K = fmpq_mpoly_ctx.get(tuple(map(str, vr)))

    def conv(f):
        return K.from_dict({m: fmpq(str(b)) for m, b in s.Poly(f, *vr).terms()})

    z1 = [conv(ff[t]) for t in V]
    F = sum(
        (
            int(b) * s.prod(v**i for v, i in zip(z1, m) if i)
            for m, b in R.to_dict().items()
        ),
        K.constant(0),
    )
    # Pull back the four candidate quadrics; a9 = x9+x14.
    cones = [[0, 6, 7, 13], [2, 4, 5, 12], [4, 6, 9, 14], [9, 14]]
    cuts = [[conv(ff[x[i]]) for i in row] for row in cones]
    cuts[-1] += [conv(ff[x[12]] - ff[x[4]]), conv(ff[x[13]] - ff[x[6]])]
    return F, vr, cuts, K


def bound(gs, vs, K, depth, cuts):
    if depth <= 0 or any(not any(row) for row in cuts):
        return
    gs = sorted((g for g in gs if g), key=lambda f: (len(f), f.total_degree()))
    assert gs
    if depth == 1 or gs[0].is_constant():
        return
    if depth == 2 and reduce(lambda g, h: g.gcd(h), gs).is_constant():
        return
    opt = []
    for g in gs[:16]:
        cand = []
        unit, fac = g.factor()
        assert unit and g == unit * s.prod(f**b for f, b in fac)
        for f, b in fac:
            for n in sorted(vs):
                t = f.derivative(n)
                if t and t.is_constant():
                    cand.append((n, f, t))
                    break
            else:
                break
        else:
            opt.append(cand)
            if len(cand) == 1:
                break
    assert opt
    for n, f, t in min(opt, key=len):
        sub = list(K.gens())
        sub[n] = sub[n] - f / t
        assert not f.compose(*sub) and not sub[n].derivative(n)
        bound(
            [g.compose(*sub) for g in gs],
            vs - {n},
            K,
            depth - 1,
            [[g.compose(*sub) for g in row] for row in cuts],
        )


def orders(R, A, B):
    F, vr, cuts, K = chart(R, A, B)
    G = [F]
    E = []
    zero = {"c": 0}
    for v0 in {4: [], 6: [4], 12: [4], 13: [4, 6, 12]}[A] + {
        9: [],
        14: [9],
        8: [9],
        3: [8, 9, 14],
    }[B]:
        if x[v0] in vr:
            zero[str(x[v0])] = 0
    vs = {j for j, z in enumerate(vr) if str(z) not in zero}
    for k in range(4):
        for g in G:
            e = g.subs(zero)
            if e:
                E.append(e)
        if k:
            limit = [None, 7, 5, 3][k]
            allowed = [[g.subs(zero) for g in row] for row in cuts] if k == 1 else []
            bound(E, vs, K, len(vs) - limit, allowed)
        if k < 3:
            G = list(
                {
                    str(h): h for g in G for b in vr if (h := g.derivative(str(b)))
                }.values()
            )
    print("PASS: orders", A, B, flush=True)


def slices(a, o, Y):
    p = 101
    rng = np.random.default_rng(461)
    assert all(
        b.is_Integer and abs(b) <= 100
        for w in [*(Y.diff(t) for t in a), *(s.hessian(f, a) for f in o)]
        for b in w
    )
    C = np.array([[int(b) for b in Y.diff(t)] for t in a], dtype=np.int64)
    H = np.array([s.hessian(q, a).tolist() for q in o], dtype=np.int64)
    for zero in ([4, 6, 12, 13], [3, 8, 9, 14]):
        for r in [6, 7, 8, 9]:
            k = 12 - r
            b = r + 1
            h = comb(k + b - 1, b)
            R = rng.integers(p, size=(k, 15))
            R[:, zero] = 0
            assert nmod_mat(R.tolist(), p).rank() == k
            X = rng.integers(p, size=(h + 8, k))
            u = X @ R % p
            M = (u @ C % p).reshape(-1, 16, 16)
            D = (((u @ H) * u).sum(axis=2)) % p
            V = np.stack(
                [
                    X[:, c].prod(axis=1) % p
                    for c in combinations_with_replacement(range(k), b - 2)
                ]
            )
            Q = np.vstack([V * w % p for w in D])
            t = nmod_mat(Q.tolist(), p).rank()
            rows = Q.tolist()
            for _ in range(h - t + 10):
                L = rng.integers(p, size=(b, 16))
                W = rng.integers(p, size=(16, b))
                rows.append(
                    [int(nmod_mat(A, p).det()) for A in (L @ M @ W % p).tolist()]
                )
            value = nmod_mat(rows, p).rank()
            print(zero, r, h, t, value, flush=True)
            assert value == h


if __name__ == "__main__":
    assert __debug__
    a, o, Y, _ = inputs()
    R = sextic(a, o, Y)
    crossing(a, Y, R)
    for A, B in product([4, 6, 12, 13], [9, 14, 8, 3]):
        orders(R, A, B)
    assert len(list(components(a, o, Y))) == 4
    slices(a, o, Y)
