"""Check the residual norms, graph ranks and quartic minors for the proper through-centre flag."""

from random import Random
from functools import reduce
import sympy as sp
from verify_sectional_seventeen_triangle_exact_cross_pencils import (
    B,
    C,
    K,
    L,
    P,
    Q,
    W,
    choose,
    coefficient_rank,
    d,
    jets,
    m,
    p,
    pairs,
    x,
    y,
)
from flint import nmod_poly, nmod_mat
from itertools import product
from itertools import combinations

U = sp.symbols("U")
cs = []
for el in C:
    if coefficient_rank([B * m, *cs, el], 3) > len(cs) + 1:
        cs.append(el)
assert len(cs) == 3
q, q1 = choose(Q), Q[0] + 2 * Q[1]
k = choose(K)


def mod(v):
    v = sp.Rational(v)
    return int(v.p) * pow(int(v.q), -1, p) % p


def pol(f):
    return nmod_poly(
        [mod(z) for z in reversed(sp.Poly(f, U, domain=sp.QQ).all_coeffs())], p
    )


def normalize(v):
    gcdv = reduce(lambda a, b: a.gcd(b), v)
    return [z // gcdv for z in v]


def evalhp(f, coord, d):
    xx, yy, zz = coord
    return sum(
        (
            int(mod(n)) * xx**i * yy**j * zz ** (d - i - j)
            for (i, j), n in sp.Poly(f, x, y).terms()
        ),
        nmod_poly([], p),
    )


def modratcoord(coord):
    return normalize([pol(z) for z in coord])


def maps():
    out = []
    for i, (pt, dr) in enumerate(jets):

        def rat(f):
            return f.diff(y).subs({x: pt[0], y: pt[1]}) / (L * B * m).diff(y).subs(
                {x: pt[0], y: pt[1]}
            )

        Aj = [sp.expand(f - rat(B * f) * L * m) for f in (q, q1)]
        J = k - rat(m * k) * L * B
        Cj = [f - rat(L * f) * B * m for f in cs]

        def frompar(xyz, aj=Aj):
            coord = modratcoord(xyz)
            Qp = normalize([evalhp(f, coord, 2) for f in aj])
            Cp = normalize([evalhp(f, coord, 3) for f in Cj])
            return (Qp, Cp)

        comp = []
        for f, e in sp.factor_list(J)[1]:
            assert e == 1
            deg = sp.Poly(f, x, y).total_degree()
            if deg == 1:
                comp.append(frompar((U, sp.Rational(pt[1], pt[0]) * U, 1)))
                continue
            if deg == 3:
                h = sp.Poly(0, x, y)
                for z, e in sp.factor_list(sp.gcd(*Aj))[1]:
                    if (
                        z.subs({x: pt[0], y: pt[1]}) == 0
                        and z.subs({x: d[0], y: d[1]}) == 0
                    ):
                        h = z
                assert h != 0
                inter = sp.factor(f.subs(y, sp.solve(h, y)[0]))
                scalar = next(
                    (z for z in sp.solve(inter, x) if z not in (pt[0], d[0])), None
                )
                assert scalar is not None
                r = sp.solve(h, y)[0].subs(x, scalar)
                E = normalize([pol(z.subs({x: scalar, y: r})) for z in Cj])
                comp.append(
                    ([nmod_poly([0], p), nmod_poly([1], p)], E)
                )  # constant chart separately tagged
                Aj = [sp.cancel(a / h) for a in Aj]
            un = sp.Poly(sp.expand(f.subs(y, U * x)), x)
            X = -un.nth(deg - 1)
            Z = un.nth(deg)
            coordinate = modratcoord((X, U * X, Z))
            assert max(r.degree() for r in coordinate) == deg
            a = normalize([evalhp(z, coordinate, 2 if deg == 2 else 1) for z in Aj])
            frow = normalize([evalhp(z, coordinate, 3) for z in Cj])
            comp.append((a, frow))
        assert [
            (max(h.degree() for h in qs), max(h.degree() for h in bs))
            for qs, bs in comp
        ] == ([(1, 1), (2, 2)] if i < 2 else [(0, 0), (2, 3)])
        assert len(comp) == 2

        out.append(comp)
    return out


def check_boundary(curves):
    """The normalized covers are etale at the common forbidden parameter."""
    for row in curves:
        for pair, _ in row:
            degree = max(h.degree() for h in pair)
            if degree > 0:
                fibre = pair[0] + 571 * pair[1]
                assert (
                    fibre.degree() == degree
                    and fibre.gcd(fibre.derivative()).degree() == 0
                )
    for point, _ in jets:
        coordinates = {x: point[0], y: point[1]}
        scalar = (m * k).diff(y).subs(coordinates) / (L * B * m).diff(y).subs(
            coordinates
        )
        cubic = k - scalar * L * B
        initial = pol(sp.Poly(cubic.subs(y, U * x), x).nth(2))
        assert initial.degree() == 2 and initial.gcd(initial.derivative()).degree() == 0
        assert initial(5) != 0 and initial(pow(3, -1, p)) != 0


def normat(rr, t):
    mats = []
    degrees = []
    leading = []
    for q, forms in rr:
        n = max(x.degree() for x in q)
        if n == 0:
            mats.append([nmod_mat([[int(z[0])]], p) for z in forms])
            degrees.append(1)
            leading.append((1, 0))
            continue
        h = q[1] if t is None else q[0] + t * q[1]
        if h.degree() != n:
            return None
        lc = int(h[n])
        lo = pow(lc, -1, p)
        M = nmod_mat(
            [
                [
                    int(j == i - 1) if j < n - 1 else -int(h[i]) * lo % p
                    for j in range(n)
                ]
                for i in range(n)
            ],
            p,
        )
        I = M**0
        z = I * 0
        mats.append(
            [sum(((M**j) * int(f[j]) for j in range(f.degree() + 1)), z) for f in forms]
        )
        degrees.append(n)
        leading.append((lc, max(f.degree() for f in forms)))
    inds = list(product(*(range(h) for h in degrees)))
    val = lambda k, l: int(
        nmod_mat(
            [[row[j][k[i], l[i]] for j in range(3)] for i, row in enumerate(mats)], p
        ).det()
    )
    R = int(nmod_mat([[val(i, j) for j in inds] for i in inds], p).det())
    for n, (lc, fdeg) in zip(degrees, leading):
        R = R * pow(lc, fdeg * len(inds) // n, p) % p
    return R


def interp(xx, yy):
    r = nmod_poly([], p)
    h = nmod_poly([1], p)
    for x, y in zip(xx, yy):
        r += h * ((y - int(r(x))) * pow(int(h(x)), -1, p) % p)
        h *= nmod_poly([-x, 1], p)
    return r


def norms(md):
    out = []
    for choice in product(*[range(2)] * 3):
        rr = [r[j] for r, j in zip(md, choice)]
        ds = [max(1, *[q.degree() for q in r[0]]) for r in rr]
        size = ds[0] * ds[1] * ds[2]
        degree = sum(
            size // d * max(f.degree() for f in r[1])
            for r, d in zip(rr, ds)
            if max(q.degree() for q in r[0]) > 0
        )
        xx = []
        yy = []
        for t in range(90):
            z = normat(rr, t)
            if z is not None:
                xx.append(t)
                yy.append(z)
            if len(xx) > degree + 3:
                break
        a = interp(xx[: degree + 1], yy[: degree + 1])
        assert all(a(t) == b for t, b in zip(xx, yy))
        assert a.degree() == degree and int(a[degree]) == normat(rr, None)
        bdry = nmod_poly([438, 1], p)
        mult = 0
        r = a
        while not r % bdry:
            r = r // bdry
            mult += 1
        index = 4 * choice[0] + 2 * choice[1] + choice[2]
        assert (degree, mult) == [
            (2, 1),
            (7, 6),
            (4, 1),
            (14, 10),
            (4, 1),
            (14, 10),
            (8, 1),
            (28, 16),
        ][index]
        print("fibre factors", choice, degree, mult, r.factor(), flush=True)
        out.append((choice, a))
    return out


from flint import fq_default_ctx, fq_default_poly_ctx
from functools import lru_cache


def val(h, t, ctx):
    r = ctx(0)
    for i in reversed(range(h.degree() + 1)):
        r = r * t + int(h[i])
    return r


def canon(v):
    scalar = next((w for w in v if w != 0), None)
    if scalar is None:
        return None
    return [w / scalar for w in v]


def cross(a, b):
    return [
        a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3]
        for i in range(3)
    ]


def rootsall(Qr, Cp, qt, ctx):
    n = max(f.degree() for f in Qr)
    if n == 0:
        return [[ctx(int(h[0])) for h in Cp]]
    fieldpoly = fq_default_poly_ctx(ctx)
    h = fieldpoly([ctx(int(Qr[0][i])) + qt * int(Qr[1][i]) for i in range(n + 1)])
    assert not h.is_zero()
    roots = h.roots()
    assert sum(e for _, e in roots) == h.degree()
    out = [[val(f, u, ctx) for f in Cp] for u, _ in roots]
    if h.degree() < n:
        out.append([ctx(int(f[max(g.degree() for g in Cp)])) for f in Cp])
    return out


SAMP = ((0, 0), (sp.Rational(1, 3), sp.Rational(1, 9)))
srows = [[mod(f.subs({x: u, y: v})) for f in cs] for u, v in SAMP]


def cases():
    md = maps()
    tests = norms(md)
    fact = {}
    for choice, ff in tests:
        for f, e in ff.factor()[1]:
            if f == nmod_poly([438, 1], p):
                continue
            fact.setdefault(tuple(map(int, f.coeffs())), []).append(choice)
    for key, opts in fact.items():
        d = len(key) - 1
        ctx = fq_default_ctx(p, 2 * d)
        poly = fq_default_poly_ctx(ctx)
        qt = poly(list(key)).roots()[0][0]
        seen = []
        for opt in opts:
            rr = [r[j] for r, j in zip(md, opt)]
            for r1, r2, r3 in product(*(rootsall(*r, qt, ctx) for r in rr)):
                Cc = (
                    canon(cross(r1, r2)) or canon(cross(r1, r3)) or canon(cross(r2, r3))
                )
                assert Cc is not None
                if (
                    sum((u * v for u, v in zip(Cc, r1)), ctx(0)) != 0
                    or sum((u * v for u, v in zip(Cc, r2)), ctx(0)) != 0
                    or sum((u * v for u, v in zip(Cc, r3)), ctx(0)) != 0
                ):
                    continue
                if Cc in seen:
                    continue
                seen.append(Cc)
                bad = [
                    sum((u * v for u, v in zip(Cc, row)), ctx(0)) == 0 for row in srows
                ]
                assert not any(bad)
                yield (
                    key,
                    ctx,
                    qt,
                    Cc,
                    "c" if bad[0] else "B∩m" if bad[1] else "check",
                )


fns = [L * B * m, B * q, B * q1, m * k, *[L * f for f in cs]]
pre = sp.lambdify((x, y), fns + W, "math")
values = [pre(xx, yy) for xx, yy in P]
prioreval = sp.lambdify((x, y), [f.diff(y) for f in fns], "math")
priorvalues = [prioreval(*point) for point, _ in jets]
# Fixed independent-row selection for the generic sample; add all rows when rank < 99.
rng = Random(1292)
order = rng.sample(range(312), 312)


def calc(ctx, qt, cc):
    def qforms(vals):
        f0, fa, fb, f2, *cl = vals[:7]
        f = [
            ctx(f0 % p),
            ctx(fa % p) + qt * (fb % p),
            ctx(f2 % p),
            sum((c * (int(a) % p) for c, a in zip(cc, cl)), ctx(0)),
        ]
        return [f[i] * f[j] for i, j in pairs]

    mat = []
    zero = ctx(0)
    for vals in values:
        qs = qforms(vals)
        old = [int(a) % p for a in vals[7:]]
        sh = [[a * g for a in qs] for g in old]
        row = [[zero] * 100 for _ in range(4)]
        for h, (i, j) in enumerate(pairs):
            row[i][10 * h : 10 * h + 10] = sh[j]
            if i != j:
                row[j][10 * h : 10 * h + 10] = sh[i]
        mat.extend(row)

    def echelon(rows):
        rows = list(rows)
        pivot = []
        k = 0
        for j in range(100):
            i = next((b for b in range(k, len(rows)) if rows[b][j] != 0), None)
            if i is None:
                continue
            rows[k], rows[i] = rows[i], rows[k]
            pv = rows[k]
            inv = 1 / pv[j]
            for z in rows[k + 1 :]:
                if z[j] != 0:
                    mult = z[j] * inv
                    z[j:] = [u - mult * v for u, v in zip(z[j:], pv[j:])]
            k += 1
            pivot.append(j)
            if k == len(rows):
                break
        return rows[:k], pivot

    eche, piv = echelon([mat[i].copy() for i in order[:165]])
    if len(piv) < 99:
        eche, piv = echelon([mat[i].copy() for i in order])
    if len(piv) != 99:
        return len(piv), None
    vv = [zero] * 100
    free = next(iter(set(range(100)) - set(piv)))
    vv[free] = ctx(1)
    for z, j in reversed(list(zip(eche, piv))):
        vv[j] = -sum((u * v for u, v in zip(z[j + 1 :], vv[j + 1 :])), zero) / z[j]
    assert all(sum((a * b for a, b in zip(row, vv)), zero) == 0 for row in mat)
    return vv


def rank_over_field(rows):
    rows = [v.copy() for v in rows]
    r = 0
    for j in range(len(rows[0])):
        k = next((i for i in range(r, len(rows)) if rows[i][j] != 0), None)
        if k is None:
            continue
        rows[r], rows[k] = rows[k], rows[r]
        pv = rows[r]
        inv = 1 / pv[j]
        for row in rows[r + 1 :]:
            if row[j] != 0:
                mul = row[j] * inv
                row[j:] = [a - mul * b for a, b in zip(row[j:], pv[j:])]
        r += 1
    return r


def quartic_rank(ctx, vv):
    zero = ctx(0)
    mat = [[None] * 4 for _ in range(4)]
    for h, (i, j) in enumerate(pairs):
        mat[i][j] = mat[j][i] = vv[10 * h : 10 * h + 10]
    assert rank_over_field([vv[10 * h : 10 * h + 10] for h in range(10)]) in (9, 10)
    mon = [tuple(int(i == j) + int(k == j) for j in range(1, 4)) for i, k in pairs]
    quart = [
        (i, j, k) for i in range(5) for j in range(5 - i) for k in range(5 - i - j)
    ]
    minors = []
    for i, k in combinations(range(4), 2):
        for j, l in combinations(range(4), 2):
            if (i, k) > (j, l):
                continue
            f = dict.fromkeys(quart, zero)
            for e, a, b in zip(mon, mat[i][j], mat[i][l]):
                for u, c, d in zip(mon, mat[k][l], mat[k][j]):
                    h = tuple(z + w for z, w in zip(e, u))
                    f[h] = f[h] + a * c - b * d
            minors.append(list(f.values()))
    return rank_over_field(minors)


if __name__ == "__main__":
    check_boundary(maps())
    total = 0
    points = 0
    qs = set()
    for key, ctx, qt, cc, status in cases():
        assert status == "check"
        vec = calc(ctx, qt, cc)
        assert isinstance(vec, list) and quartic_rank(ctx, vec) == 19
        print("verified rank 99 and quartic rank 19", key, flush=True)
        points += 1
        total += len(key) - 1
        qs.add(key)
    assert (points, total, len(qs), sum(len(q) - 1 for q in qs)) == (21, 35, 17, 31)
