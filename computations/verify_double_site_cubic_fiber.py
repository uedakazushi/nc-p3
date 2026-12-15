"""General triples: residual matrix space, twisted cubic and quartic saturation test."""

from itertools import combinations_with_replacement
import numpy as np
import sympy as s
from flint import fmpz_mpoly_ctx, nmod_mat
from verify_double_site_projection import blocks, residual, minor_rank


def curve(i, j, k, l, q, r, t):
    d = i * l - j * k
    u, v, w = q - t, r - t, q + r - t
    h = 1 - t * w
    den = (q - r) * (t - w) * h
    R = [d * (-u) * (t - w) * x for x in [-1, -w, t, 1]]

    def T(x, y):
        return [
            u * (-t * x + w * y),
            (r * t * (w - t) - v) * x - u * y,
            -u * x + (q * w * (w - t) - v) * y,
        ]

    return R + [den] + T(v * i - u * k, v * j - u * l) + T(u * i - v * k, u * j - v * l)


def identity(inputs):
    F, E, (A, B, C, D, P, R) = inputs
    variables = sorted(F.free_symbols | E.free_symbols, key=str)
    assert all(
        v.is_Integer for g in list(F) + list(E) for v in s.Poly(g, *variables).coeffs()
    )
    X = fmpz_mpoly_ctx.get(tuple("ijklqrt")).gens()
    i, j, k, l, q, r, t = X
    y = curve(*X)
    z = y[4]
    val = [0, i * z, j * z, 0, k * z, l * z, z, q * z, r * z, z] + y[:4] + y[5:]
    var = [*A[:3], *C[:3], *P, *R, *B[:3], *D[:3]]

    def at(g):
        return s.lambdify(var, g.tolist())(*val)

    assert not any(x for row in at(E) for x in row)
    x = s.symbols("i j k l q r")
    a, b, c, d, e, f = x
    U = F[:8, :8].subs(dict(zip(var[:10], [0, a, b, 0, c, d, 1, e, f, 1])))
    N, den = U.to_DM().inv_den()
    T = s.lambdify(x, N.to_Matrix().tolist())(*X[:6])
    den = s.lambdify(x, den.as_expr())(*X[:6])
    assert den == -4 * (i * l - j * k) ** 4 * (q * r - 1) ** 4
    # All six input matrices are multiplied by z, so U is multiplied by z^2.
    M = np.array(at(F), dtype=object)
    L = M[8:, :8] @ np.array(T, dtype=object)
    assert not any(
        (
            L @ M[:8, 8:]
            - np.vectorize(lambda x: x * (den * z * z), otypes=[object])(M[8:, 8:])
        ).flatten()
    )
    print("PASS polynomial Schur")


def coeff(inputs):
    F, E, (A, B, C, D, P, R) = inputs
    var = [*A[:3], *C[:3], *P, *R, *B[:3], *D[:3]]
    x = s.symbols("i j k l q r")
    a, b, c, d, e, f = x
    U = F[:8, :8].subs(dict(zip(var[:10], [0, a, b, 0, c, d, 1, e, f, 1])))
    N, den = U.to_DM().inv_den()
    X = fmpz_mpoly_ctx.get(tuple("ijklqrabcdABCDEF")).gens()
    i, j, k, l, q, r, *y = X
    T = s.lambdify(x, N.to_Matrix().tolist())(*X[:6])
    den = s.lambdify(x, den.as_expr())(*X[:6])
    assert den == -4 * (i * l - j * k) ** 4 * (q * r - 1) ** 4
    val = (
        [0, i, j, 0, k, l, 1, q, r, 1] + [g * (i * l - j * k) for g in y[:4]] + y[4:10]
    )
    M = np.array(s.lambdify(var, F.tolist())(*val), dtype=object)
    L = M[8:, :8] @ np.array(T, dtype=object)
    S = np.vectorize(lambda x: x * den, otypes=[object])(M[8:, 8:]) - L @ M[:8, 8:]
    groups = {}
    for index, g in enumerate(S.flatten()):
        for m, c in g.to_dict().items():
            assert sum(m[6:]) <= 2
            mon = m[6:] + (2 - sum(m[6:]),)
            if mon not in groups:
                groups[mon] = [{} for _ in range(64)]
            groups[mon][index][m[:6]] = int(c)
    assert len(groups) == 45 and all(sum(m[4:10]) <= 1 for m in groups)
    # Each row has one entry per degree-two monomial containing R or z.
    return list(zip(*groups.values()))


def rank(data):
    ctx = fmpz_mpoly_ctx.get(tuple("ijklqr"))

    def clean(row):
        g = None
        for v in row:
            if v:
                g = v if g is None else g.gcd(v)
            if g == 1:
                return row
        if not g:
            return []
        return [v // g if v else v for v in row]

    # Primitive polynomial rows. Each pivot is nonzero in the fraction field.
    M = [clean([ctx.from_dict(a) for a in row]) for row in data]
    n = 0
    while any(M):
        a = min(
            (sum(map(len, row)), len(v), i, j)
            for i, row in enumerate(M)
            for j, v in enumerate(row)
            if v
        )
        _, _, i, j = a
        row = M.pop(i)
        piv = row[j]
        n += 1
        for k, t in enumerate(M):
            if not t or not t[j]:
                continue
            g = t[j].gcd(piv)
            b = t[j] // g
            c = piv // g
            M[k] = clean([c * x - b * y for x, y in zip(t, row)])
    assert n == 30
    print("PASS generic dimension", n)


def special(inputs):
    U, L, Q, w, E, B, D = residual(inputs, [0, 2, 1, 0, 1, 3, 1, 3, 2, 1])
    K = Q.reshape(64, 1)
    pairs = list(combinations_with_replacement(range(5), 2))
    W = U.row_join(
        s.Matrix.hstack(*[K.diff(w[i]).diff(w[j]) / (1 + (i == j)) for i, j in pairs])
    )
    pivots = W.to_DM().rref()[1]
    assert len(pivots) == 30
    minor_rank(W[:, list(pivots)], [(i,) for i in range(30)], (465, 465))

    # Homogenize the base as well as the complement.
    ring = w + [*B[:3], *D[:3]]
    z = w[-1]
    base = [s.cancel(z**2 * g.subs({x: x / z for x in ring if x != z})) for g in E[:3]]
    entries = L * s.Matrix(ring[5:]) + K
    p = 1009
    index = {m: i for i, m in enumerate(combinations_with_replacement(range(11), 4))}
    rows = []
    for g in base + list(entries):
        terms = {}
        for exp, c in s.Poly(g, *ring, domain=s.QQ).terms():
            mon = tuple(i for i, n in enumerate(exp) for _ in range(n))
            assert len(mon) == 2 or not c
            if c:
                terms[mon] = int(c.p) * pow(int(c.q), -1, p) % p
        for m in combinations_with_replacement(range(11), 2):
            row = [0] * len(index)
            for h, c in terms.items():
                row[index[tuple(sorted(m + h))]] = c
            rows.append(row)
    assert len(index) == 1001 and nmod_mat(rows, p).rank() == 895
    print("PASS quartics mod 1009: 1001 - 895 = 106")
    t = s.Symbol("t")
    C = s.Matrix(curve(2, 1, 1, 3, 3, 2, t))
    a = s.Matrix.hstack(
        *[C.expand().applyfunc(lambda x: x.coeff(t, n)) for n in range(4)]
    )
    b = a[:4, :] - s.Matrix([0, 5, 5, 0]) * a[4, :]
    bd = a[5:8, :] - a[8:, :]
    assert a.rank() == 4 and a[:5, :].rank() == 3 and b.col_join(bd).rank() == 3
    print("PASS cubic ranks 4, 3, 3")


if __name__ == "__main__":
    inputs = blocks()
    identity(inputs)
    rank(coeff(inputs))
    special(inputs)
