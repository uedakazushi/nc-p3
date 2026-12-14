"""Exact comparison of the two off-diagonal Schur determinants and orbit minors."""

from collections import Counter
from functools import reduce
from itertools import product
from operator import xor
from flint import fmpz_mpoly_ctx
from verify_rectangle_component_smoothing import word, K
from verify_klein_elliptic_completion import gram_twist, coeffs
import sympy as s

a, b, c, d, z = s.symbols("a b c d z")


def matrices(a, b, c, d, z, t):
    A = s.Matrix([[a, b], [c, d]])
    W = gram_twist(A, -A, z, -s.S.One)[0]
    words = [q for q in product(K, repeat=4) if reduce(xor, q) == t]

    def w(q):
        i, j, k, l = q
        return W[i * 4 + j, k * 4 + l]

    eqs = []
    den = 1
    for p in [0, 1]:
        L, R = {}, {}
        for h in K:
            M = s.Matrix(4, 4, lambda i, j: w(word(p, i, j, h, h)))
            if h < 2:
                B = M[:2, 2:]
                C = M[2:, :2]
                A0 = M[:2, :2]
                den *= B.det() ** 3 * C.det() ** 3 / A0.det() ** 3
                L[h] = s.eye(2).row_join(-A0 * C.inv())
                R[h] = s.eye(2).col_join(-B.inv() * A0)
                continue

            n = 1
            M0 = M[:n, :n]
            den *= M0.det() ** (4 - (2 if (h ^ t) < 2 else 1))
            L[h] = (-M[n:, :n] * M0.inv()).row_join(s.eye(4 - n))
            R[h] = (-M0.inv() * M[:n, n:]).col_join(s.eye(4 - n))
        for h in K:
            g = h ^ t
            for i, j in product(range(L[h].rows), range(R[g].cols)):
                row = {
                    word(p, k, l, h, g): L[h][i, k] * R[g][l, j]
                    for k, l in product(K, repeat=2)
                }
                eqs.append([row.get(q, 0) for q in words])
    orb = s.Matrix(
        [
            [w(q[:p] + (q[p] ^ t,) + q[p + 1 :]) if q[p] == i else 0 for q in words]
            for p, i in product(K, repeat=2)
        ]
    )
    return s.Matrix(eqs), orb, den


ctx = fmpz_mpoly_ctx.get(("a", "b", "c", "d", "z"))


def pol(p):
    return ctx.from_dict(
        {k: int(v) for k, v in s.Poly(p, a, b, c, d, z, domain=s.ZZ).terms()}
    )


def det(mat):
    """Fraction-free elimination, retaining each removed row content and pivot exponent."""
    m = [[pol(x) for x in row] for row in mat.tolist()]
    n = len(m)
    sign = 1
    facs = []
    pivs = []
    for u in range(n - 1):
        i, j = min(
            ((i, j) for i, j in product(range(u, n), repeat=2) if m[i][j]),
            key=lambda ij: len(m[ij[0]][ij[1]]),
        )
        if i != u:
            m[i], m[u] = m[u], m[i]
            sign *= -1
        if j != u:
            for row in m:
                row[j], row[u] = row[u], row[j]
            sign *= -1
        piv = m[u][u]
        for i in range(u + 1, n):
            for j in range(u + 1, n):
                m[i][j] = m[i][j] * piv - m[i][u] * m[u][j]
        for i in range(u + 1, n):
            v = reduce(lambda a, b: a.gcd(b), m[i][u + 1 :])
            if not v.is_one():
                facs.append(v)
                for j in range(u + 1, n):
                    m[i][j] = m[i][j] / v
        pivs.append((piv, n - u - 2))
    facs.append(sign * m[-1][-1])
    return [(p, 1) for p in facs] + [(p, -i) for p, i in pivs]


def check_ratio(factors):
    num = ctx.constant(1)
    den = ctx.constant(1)

    cnt = Counter()
    for v, k in factors:
        if not k:
            continue
        c, l = v.factor()
        assert c and v == reduce(lambda w, p: w * p[0] ** p[1], l, ctx.constant(int(c)))
        if k > 0:
            num *= int(c) ** k
        else:
            den *= int(c) ** (-k)
        for p, i in l:
            cnt[str(p)] += i * k
    print("determinant ratio up to sign", num**2 == den**2 and not any(cnt.values()))
    assert num**2 == den**2 and not any(cnt.values())


if __name__ == "__main__":
    for t in (2, 3):
        E, O, den = matrices(a, b, c, d, z, t)
        J0 = [
            j
            for j, q in enumerate(
                q for q in product(K, repeat=4) if reduce(xor, q) == t
            )
            if sum(i >> 1 for i in q) == 1
        ]
        J = sorted(
            J0[i] for i in O[:, J0].subs({a: 13, b: 3, c: 5, d: 7, z: 9}).rref()[1]
        )
        print(J, s.factor(den), flush=True)
        assert len(J) == 16
        I = [j for j in range(64) if j not in J]
        D = a * d - b * c
        F = 2 * (z - 1) * ((a + d) * (b * z + c) + (z + 1) * (a * d + b * c))
        e = det((z * (z - 1) * E[:, I]).applyfunc(s.cancel))
        o = det((D * O[:, J]).applyfunc(s.cancel))
        check_ratio(
            e
            + [(v, -k) for v, k in o]
            + [
                (pol(s.cancel(den * D**12)), 1),
                (pol(D), 8),
                (pol(F), -4),
                (pol(z * (z - 1)), -48),
            ]
        )
    _, P, Q = coeffs(a, b, c, d, z, -s.S.One)
    for u, v, _ in [P, Q]:
        assert s.cancel(2 * u * D + v - F / (2 * D * (z**2 - 1))) == 0
        assert u.subs({a: 2, b: 3, c: 5, z: 3, d: -s.Rational(88, 22)}) != 0
