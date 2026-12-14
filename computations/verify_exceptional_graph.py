"""Recover the gauge-fixed exceptional graph and check all arrow subsets over Q.

The order-one bracket is D wedge N. Degree here is the weight, not the
degree in the four letters. The unknowns of orders 3,5 and 2,4 are exactly
the graph corrections and the symmetric coupling corrections, respectively.
"""

from itertools import product, combinations, combinations_with_replacement
import sympy as s

X = s.symbols("t x y z")
P = list(combinations(range(4), 2))
S = list(combinations_with_replacement(range(4), 2))


def equations(mask):
    d = s.diag(-5, -1, 3, 7)
    n = s.zeros(4)
    for j in mask:
        n[j, j - 1] = 1
    u = d * s.Matrix(X)
    v = n * s.Matrix(X)
    biv = u * v.T - v * u.T
    B = s.zeros(4)
    unknown = []
    for i, j in P:
        B[i, j] = biv[i, j]
        for a, b in S:
            if i + j - a - b in (3, 5):
                h = s.Symbol(f"b{i}{j}{a}{b}")
                unknown.append(h)
                B[i, j] += h * X[a] * X[b]
        B[j, i] = -B[i, j]
    linear = []
    for Z in [n] + [
        s.diag(*[int(i < k) for i in range(4)]) for k in (1, 2, 3) if k not in mask
    ]:
        L = (
            B.applyfunc(
                lambda p: sum(p.diff(x) * w for x, w in zip(X, Z * s.Matrix(X)))
            )
            - Z * B
            - B * Z.T
        )
        linear.extend(c for p in L for c in s.Poly(p, *X).coeffs())
    linear.append(s.Symbol("b1200"))
    R = s.zeros(16, 6)
    for l, (i, j) in enumerate(P):
        R[4 * i + j, l] = 1
        R[4 * j + i, l] = -1
        H = s.hessian(B[i, j], X) / 2
        for a, b in product(range(4), repeat=2):
            R[4 * a + b, l] -= H[a, b]
    M = s.zeros(6)
    for p, q in combinations_with_replacement(range(6), 2):
        v = P[p] + P[q]
        if sum(v) == 6:
            M[p, q] = M[q, p] = s.LeviCivita(*v)
        elif sum(v) < 6 and sum(v) % 2 == 0:
            h = s.Symbol(f"m{p}{q}")
            unknown.append(h)
            M[p, q] = M[q, p] = h
    W = R * M * R.T
    eq = [
        s.expand(W[4 * a + b, 4 * c + d] + W[4 * b + c, 4 * d + a])
        for a, b, c, d in product(range(4), repeat=4)
    ]
    assert M.det() == 1 or M.det() == -1
    return unknown, linear + eq, B - biv


def verify():
    unknown, eq, _ = equations([1, 2, 3])
    full = {}
    while unknown:
        linear = [p for p in eq if p and s.Poly(p, *unknown).total_degree() <= 1]
        matrix, rhs = s.linear_eq_to_matrix(linear, unknown)
        reduced, pivots = matrix.row_join(rhs).rref()
        assert pivots and len(unknown) not in pivots
        free = [j for j in range(len(unknown)) if j not in pivots]
        solved = {
            unknown[j]: reduced[i, -1] - sum(reduced[i, k] * unknown[k] for k in free)
            for i, j in enumerate(pivots)
        }
        print("pivots", solved)
        full = {k: v.subs(solved) for k, v in full.items()} | solved
        unknown = [unknown[j] for j in free]
        eq = [s.expand(p.subs(solved)) for p in eq]
    assert not any(eq)
    assert [
        full[s.Symbol(k)] for k in ["b0300", "b1301", "b2300", "b2302", "b2311"]
    ] == [
        s.Rational(125, 12),
        s.Rational(125, 12),
        -s.Rational(625, 16),
        s.Rational(135, 4),
        -s.Rational(35, 3),
    ]
    for mask, label in (([1, 2], "m02"), ([2, 3], "m03"), ([1, 3], "m11")):
        unknown, eq, correction = equations(mask)
        ans = {u: 0 for u in unknown}
        ans[s.Symbol(label)] = full[s.Symbol(label)]
        if mask == [2, 3]:
            ans[s.Symbol("b2311")] = full[s.Symbol("b2311")]
        assert all(s.expand(p.subs(ans)) == 0 for p in eq)
        print(mask, correction.subs(ans))


if __name__ == "__main__":
    verify()
