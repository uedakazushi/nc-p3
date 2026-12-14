#!/usr/bin/env python3
"""Intrinsic triple with nonzero fourth power on the singleton.

Symbolic Schur elimination, all signs over QQ(zeta_8), the dual
normal sequence and every four-slot comparison in the stated list.
"""

from itertools import product
import sympy as s

W = {}
K = []
for w in product(range(4), repeat=4):
    if (
        (w[:2] == w[2:] and w.count(3) == 2)
        or (3 in w and 2 in w)
        or w in W
        or w.count(3) % 2
        or (len(set(w)) == 1 and w[0] != 3)
    ):
        continue
    x = s.Symbol("w" + "".join(map(str, w)))
    K.append(x)
    for _ in range(4):
        assert W.get(w, x) == x
        W[w] = x
        x *= 1 if w[-1] == 3 else -1
        w = w[-1:] + w[:-1]


def mat(Q):
    return s.Matrix([[W.get(tuple(map(int, a + b)), 0) for b in Q] for a in Q])


J = "22 20 21 02 12 00 01 10 11 33".split()
A = mat(J)
B = mat("03 13 30 31".split())
(
    w0001,
    w0002,
    w0011,
    w0012,
    w0021,
    w0022,
    w0033,
    w0101,
    w0102,
    w0111,
    w0112,
    w0121,
    w0122,
    w0133,
    w0202,
    w0211,
    w0212,
    w0221,
    w0222,
    w0313,
    w0331,
    w1112,
    w1122,
    w1133,
    w1212,
    w1222,
    w3333,
) = K


def schur(A):
    I = [0, 1, 2, 9]
    return (A - A[:, I] * A[I, I].inv() * A[I, :]).applyfunc(s.expand)


sub = {w0222: -1, w1222: 0, w0202: 0, w0212: 0, w1212: -1, w3333: 1}
L = schur(A.subs(sub))


def solution(p, v, q):
    sol = {u: 0 for u in K}
    sol.update(sub)
    sol.update(
        {w1122: p, w0331: v, w0133: 1, w0101: 1, w0011: v, w0002: p * v, w0313: q}
    )
    return sol


def elimination():
    assert L[4, 4] == -(w1122**2) - 1
    a, b, c = s.symbols("a b c")
    H = s.Matrix([[1, c, a, 0], [0, 1, b, 0], [0, 0, 1, 0], [0, 0, 0, 1]])

    def moved(l):
        return s.expand(
            sum(
                s.prod(H[int(i), j] for i, j in zip(l, w)) * x.subs(sub)
                for w, x in W.items()
            )
        )

    assert [moved(l) for l in ["0202", "0212", "1212", "0221", "1122"]] == [
        -2 * a - c**2,
        -b - c,
        -1,
        -b - c * w1122 + w0221,
        w1122,
    ]
    assert (
        B[0, 1] * B[2, 3] - B[0, 2] * B[1, 3] + B[0, 3] * B[1, 2]
        == w0313**2 - w0033 * w1133 - w0133 * w0331
    )
    for p in [s.I, -s.I]:
        F = L.subs({w1122: p, w0221: 0})
        assert F[3, 3] == -2 * w0022 and F[3, 4] == -w0122
        G = F.subs({w0022: 0, w0122: 0})
        cross = [G[j, k] for j in (3, 4) for k in range(5, 9)]
        letters = [w0012, w0021, w0102, w0112, w0121, w0211, w1112]
        assert s.linsolve(cross, *letters) == s.FiniteSet(s.Tuple(*([0] * 7)))
        M = G.subs(dict.fromkeys(letters, 0))
        assert M[5, 5] == -(w0033**2) and M[8, 8] == -(w1133**2)
        N = M.subs({w0033: 0, w1133: 0, w0133: 1})[5:9, 5:9]
        eq = [w0001, w0111, w0101 - 1, w0011 - w0331, w0002 - p * w0331, w0331**2 + 1]
        vars = [w0001, w0111, w0101, w0011, w0002, w0331]
        assert s.groebner(list(N), *vars, extension=s.I) == s.groebner(
            eq, *vars, extension=s.I
        )
    print("Even Schur elimination and odd Pfaffian verified")


def tensor(p, v, q):
    sol = solution(p, v, q)
    return {w: s.expand(e.subs(sol)) for w, e in W.items() if e.subs(sol) != 0}


def dual(p, v, q):
    # Verify all local confluence ambiguities in the two-square quotient.
    rules = {
        "zx": (1, "xz"),
        "zz": (p * v, "xx"),
        "zy": (p, "yz"),
        "yx": (-v, "xy"),
        "ty": (-q / v, "yt"),
        "tx": (-q, "xt"),
        "yy": (0, ""),
        "tt": (0, ""),
    }

    def normal(w):
        results = set()
        for i in range(len(w) - 1):
            if w[i : i + 2] in rules:
                a, t = rules[w[i : i + 2]]
                if not a:
                    results.add((0, ""))
                else:
                    b, u = normal(w[:i] + t + w[i + 2 :])
                    results.add((s.expand(a * b), u))
        assert len(results) <= 1, (w, results)
        return results.pop() if results else (1, w)

    for word in product("xyzt", repeat=3):
        normal("".join(word))
    # Rows of the quadratic dual of the quotient, followed by the two lifts.
    e = s.eye(16)

    def word(w):
        return e[4 * "XYZT".index(w[0]) + "XYZT".index(w[1]), :]

    relations = [
        word("ZT"),
        word("TZ"),
        word("XX") + p * v * word("ZZ"),
        word("ZX") + word("XZ"),
        word("YZ") + p * word("ZY"),
        word("YX") + v * word("XY"),
        word("XT") - q * word("TX"),
        word("TY") - q * word("YT"),
    ]
    for rel, factors in [
        (word("TT") - word("XY"), [-v, v, p, 1]),
        (word("YY") - p * word("ZX"), [-1, 1, -1, -v]),
    ]:
        mat = s.Matrix.vstack(*relations)
        cubic = s.Matrix.vstack(
            s.kronecker_product(mat, s.eye(4)), s.kronecker_product(s.eye(4), mat)
        )
        extra = s.kronecker_product(rel, s.eye(4)) - s.diag(
            *factors
        ) * s.kronecker_product(s.eye(4), rel)
        assert cubic.rank() == cubic.col_join(extra).rank()
        relations.append(rel)
    U = tensor(p, v, q)
    cut = s.Matrix(16, 16, [U.get(w, 0) for w in product(range(4), repeat=4)])
    R = s.Matrix.vstack(*relations)
    assert R.rank() == 10 and (R * cut).applyfunc(s.expand) == s.zeros(10, 16)


def points(p, v, q):
    # The additional branches in the chart a=A=1.
    b, c, d = s.symbols("b c d")
    B, C, D = (v * b, -c, 0) if p == -v else (-v * b, -c, -d / q)
    basis = s.groebner(
        [c**2 + p * v, b**2 + 2 * c, d if p == -v else d**2 + 2 * q * v * b],
        d,
        b,
        c,
        extension=[s.I, s.sqrt(2)],
    )
    for f in [
        c - C + p * b * B,
        c * C - p * v,
        c * B - p * b * C,
        B - v * b + d * D,
        b * D + q * d * B,
        d + q * D,
        C**2 + p * v,
        B**2 + 2 * C,
        D if p == -v else D**2 + 2 * q * v * B,
    ]:
        assert basis.reduce(s.expand(f))[1] == 0
    if p == v:
        assert s.expand((-1 / q) ** 4) == -1
    else:
        assert v**2 == -1


def check(p, v, q):
    points(p, v, q)
    dual(p, v, q)
    sol = solution(p, v, q)
    assert A.subs(sol).rank() == 4 and B.subs(sol).rank() == 2
    assert A.subs(sol)[[0, 1, 2, 9], :] == s.Matrix(
        [
            [0, 1, 0, -1, 0, 0, 0, 0, p, 0],
            [1, 0, 0, 0, 0, -p * v, 0, 0, 0, 0],
            [0, 0, 1, 0, -p, 0, 0, 0, 0, 0],
            [0, 0, 0, 0, 0, 0, 1, -v, 0, 1],
        ]
    )
    assert B.subs(sol)[:2, :] == s.Matrix([[0, q, 0, v], [-q, 0, -1, 0]])
    U = tensor(p, v, q)
    assert len(U) == 33
    diag = [1, -1, 1, -v]
    V = {w: x * diag[w[2]] * diag[w[3]] for w, x in U.items()}
    for (a, b, c, h), e in V.items():
        assert s.expand(e - V[c, b, a, h]) == s.expand(e - V[a, h, c, b]) == 0
    pairs = list(product(range(4), repeat=2))
    M = s.Matrix([[V.get((a, b, c, h), 0) for b, h in pairs] for a, c in pairs])
    assert M.rank() == (8 if p == v else 6)
    for delta in [1, -1]:
        for Q in [q, -q, s.I * q, -s.I * q]:
            if s.expand(Q**2) != delta * v:
                continue
            rho = s.cancel(Q / q)
            target = tensor(delta * p, delta * v, Q)
            assert U.keys() == target.keys()
            for j in range(8):
                # formal exponents for an eighth root s0, s0^8=1
                # s0^2=rho*l; l^2=r
                l = s.I**j / rho
                r = l**2
                slots = [[1, l * delta**k, r, (delta / rho) ** k] for k in range(4)]
                for w, e in U.items():
                    n = w.count(3)
                    prod = s.I ** (j * (n // 2)) * s.prod(
                        slots[k][a] for k, a in enumerate(w)
                    )
                    assert s.expand(e * prod - r**3 * target[w]) == 0


if __name__ == "__main__":
    elimination()
    for p, v, sign in product([s.I, -s.I], [s.I, -s.I], [1, -1]):
        check(p, v, s.expand(sign * s.sqrt(2) * (1 + v) / 2))
    print("All eight lifts, both opposite ranks and 256 four-position maps verified")
