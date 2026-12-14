#!/usr/bin/env python3
"""Simple fourth roots. Exact mask bounds over QQ(i), and all Bell lifts.

The four cuts are blocked by residue sums.  A bit denotes an entire twisted
cyclic orbit.  No external classification data are needed.
"""

from subprocess import run
from itertools import combinations
from verify_external_open_orbit_component import dm, flatten, orbit, WORDS
from itertools import product
import sympy as s

I = s.I
W = {}
K = []
for w in product(range(4), repeat=4):
    if (
        w in W
        or sum(w) % 4
        or (w[:2] == w[2:] and sum(w[:2]) % 4)
        or (len(set(w)) == 1 and w[0] != 2)
    ):
        continue
    x = s.Symbol("w" + "".join(map(str, w)))
    K.append(x)
    for _ in range(4):
        assert W.get(w, x) == x
        W[w] = x
        x *= -(I ** w[-1])
        w = w[-1:] + w[:-1]
J = [[(a, (j - a) % 4) for a in range(4)] for j in range(4)]
M = [s.Matrix([[W.get(a + b, 0) for b in J[-j]] for a in J[j]]) for j in range(4)]
assert len(K) == 16


def filter_sets(r):
    mask = {0: 0}
    for a in W.values():
        mask[a] = 1 << K.index(next(iter(a.free_symbols)))
    points = [[sum(set(mask[e] for e in A[p, :])) for A in M] for p in range(4)]

    def minors(A, k):
        for X in combinations(range(4), k):
            for Y in combinations(range(4), k):
                z = s.expand(A.extract(X, Y).det())
                yield X, Y, [
                    sum(mask[e] for e in c.free_symbols)
                    for c in s.Add.make_args(z)
                    if c != 0
                ]

    forbidden = [g for A, n in zip(M[:3], r) for x, y, g in minors(A, n + 1) if g]
    necessary = []
    for A, n in zip(M[:3], r):
        if n:
            ms = list(minors(A, n))
            for j in range(4):
                for k in (0, 1):
                    necessary.append({m for xy in ms if j not in xy[k] for m in xy[2]})
    result = []
    for u in range(1 << len(K)):
        if min(sum(bool(u & e) for e in g) for g in points) < 3:
            continue
        if any(sum(u & e == e for e in g) == 1 for g in forbidden):
            continue
        if any(not any(u & e == e for e in g) for g in necessary):
            continue
        result.append(u)
    return result


lengths = {18725: 2, 4824: 2, 22573: 4, 22797: 4, 1016: 4, 5104: 4, 30733: 8}
curved = {22541, 1008}


def solve(r, mask):
    V = [u for j, u in enumerate(K) if mask >> j & 1]
    E = s.Matrix([[str(u).count(str(j)) for j in range(4)] for u in V])
    piv = E.T.rref()[1]
    b = [V[i] for i in piv]
    if mask in curved:
        assert piv == (0, 3)
        assert all(E[j, :] == E[3 * (j // 3), :] for j in range(6))
    elif mask in lengths:
        assert len(b) == 3
        size = sum(next(iter(y.free_symbols)) in V for y in W.values())
        assert size == {2: 24, 4: 28, 8: 26}[lengths[mask]]
    sub = {u: int(u in b) for u in K if u in b or u not in V}
    free = [u for u in V if u not in b]
    rel = set()
    for A, j in zip(M[:3], r):
        A = A.subs(sub)
        for X in combinations(range(4), j + 1):
            for Y in combinations(range(4), j + 1):
                det = s.expand(A.extract(X, Y).det())
                if det != 0:
                    rel.add(det)
    syms = ",".join(map(str, free + [s.Symbol("u")]))
    polys = (
        ",".join(map(str, sorted(rel, key=str) + [s.prod(free) * s.Symbol("u") - 1]))
        .replace("**", "^")
        .replace("I", "i")
    )
    checks = []
    if mask in curved:
        x, y, z, w = free
        checks = (
            [x * z**2 - I, y**2 * z**2 - 1, w - z**2]
            if mask == 22541
            else [x**2 * z**2 - 1, y * z**2 - 1, w - z**2]
        )
    script = f"ring R=(0,i),({syms}),dp;minpoly=i^2+1;option(redSB);ideal A={polys};ideal G=std(A);print(dim(G));print(vdim(G));"
    for poly in checks:
        script += (
            "print(reduce(" + str(poly).replace("**", "^").replace("I", "i") + ",G));"
        )
    out = run(
        ["Singular", "-q"],
        input=script + "quit;\n",
        check=True,
        capture_output=True,
        text=True,
    )
    data = [
        line.strip()
        for line in out.stdout.splitlines()
        if line.strip() and not line.startswith("//")
    ]
    expect = (
        [1, -1, 0, 0, 0]
        if mask in curved
        else [0, lengths[mask]] if mask in lengths else [-1, 0]
    )
    assert data == list(map(str, expect)), (mask, data, out.stderr)


def enumeration():
    seen = set()
    for r, n in [((0, 3, 0), 0), ((2, 2, 0), 10), ((0, 2, 2), 5), ((2, 1, 2), 10)]:
        masks = filter_sets(r)
        assert len(masks) == n
        for m in masks:
            solve(r, m)
            if m in lengths or m in curved:
                assert m not in seen
                seen.add(m)
    assert seen == curved | lengths.keys() and sum(lengths.values()) == 28
    print("25 supports tested, 16 empty, two signed curves, length bound 28")


def bell(q, a):
    if q.count(0) != 1 or q.count(3) != 1 or q.count(1) == 1:
        return 0
    d = 1 if 1 in q else -1
    return [[0, I * a, -1, 1], [-1, 0, d, -d], [d, -d, 0, 1], [-1, 1, I / a, 0]][
        q.index(0)
    ][q.index(3)]


def line():
    B = s.Matrix([bell(q, -I) for q in WORDS])
    V = s.Matrix([int(q == (0, 3, 0, 3)) - int(q == (3, 0, 3, 0)) for q in WORDS])
    U = B + V
    eq = []
    for o in [(0, 1, 2, 3), (1, 2, 3, 0)]:
        A = flatten(U, o)
        assert dm(A).rank() == 6
        L = dm(A.T).nullspace().to_Matrix()
        R = dm(A).nullspace().transpose().to_Matrix()
        eq.extend(
            [
                [
                    L[i, 4 * q[o[0]] + q[o[1]]] * R[4 * q[o[2]] + q[o[3]], j]
                    for q in WORDS
                ]
                for i, j in product(range(10), repeat=2)
            ]
        )
    assert dm(s.Matrix(eq)).rank() == 190 and dm(orbit(U)).rank() == 60
    Id = s.eye(4)
    S = [Id] * 3 + [s.diag(1, -1, 1, 1)]
    P = [Id[:, [3, 1, 2, 0]] * s.diag(1, 1, I * (-1) ** j, 1) for j in range(4)]
    c = s.diag(1, 1, -1, 1)
    for j in range(4):
        assert P[j] ** 2 == c
        assert P[(j + 1) % 4] * S[j] == c * S[j] * P[j]
    F = [P[(j + 1) % 4] * S[j] for j in range(4)]
    assert F[3] * F[2] * F[1] * F[0] == S[3]
    for T in [B, V]:
        for j, q in enumerate(WORDS):
            assert T[WORDS.index(q[-1:] + q[:-1])] == -S[3][q[-1], q[-1]] * T[j]
            p = tuple([3, 1, 2, 0][l] for l in q)
            assert (
                T[WORDS.index(p)] == -s.prod(P[k][p[k], q[k]] for k in range(4)) * T[j]
            )


def curves():
    t = s.Symbol("t", nonzero=True)
    a = t**-4
    for h, ordr, m in [(1, [2, 0, 1, 3], 22541), (I, [0, 1, 3, 2], 1008)]:
        for e in [1, -1]:
            diag = [t, 1, e, h / t]

            def moved(w):
                q = tuple(ordr[j] for j in w)
                z = bell(q, a)
                if z == 0:
                    return s.S.Zero
                return s.cancel(
                    z
                    * (I * a if q.index(3) >= 2 else 1)
                    / s.prod(diag[l] ** p for p, l in enumerate(q))
                )

            v = [u for j, u in enumerate(K) if m >> j & 1]
            b = [moved(tuple(map(int, str(x)[1:]))) for x in v]
            expected = (
                [1, I * t**2, e * t, 1, -1 / t, t**-2]
                if h == 1
                else [1, -I / t, -1 / t**2, 1, I * e * t, -(t**2)]
            )
            values = {
                x: y * b[(j // 3) * 3] for j, (x, y) in enumerate(zip(v, expected))
            }
            for g in (b[0], b[3]):
                assert g != 0
                assert (g / t ** g.as_powers_dict().get(t, 0)).is_number
            for q in WORDS:
                assert (
                    s.cancel(
                        moved(q)
                        - W.get(q, s.S.Zero)
                        .xreplace(values)
                        .subs({x: 0 for x in K if x not in v})
                    )
                    == 0
                )


def fifth():
    R = s.zeros(6, 16)
    for j in range(1, 4):
        R[j - 1, j], R[j - 1, 4 * j] = 1, -1
    R[3, 5] = R[3, 15] = 1
    R[4, 9], R[4, 6], R[4, 12] = 1, I, -1
    R[5, 11], R[5, 14], R[5, 4] = 1, -I, -I
    M0 = dm(R).nullspace().to_Matrix()
    A = s.Matrix.vstack(
        *[s.kronecker_product(s.eye(4**p), M0, s.eye(4 ** (2 - p))) for p in range(3)]
    )
    T = dm(A).nullspace().to_Matrix()
    assert T.shape == (1, 256) and sum(bool(x) for x in T) == 28


if __name__ == "__main__":
    enumeration()
    line()
    curves()
    fifth()
    print(
        "Bell specialization, shifts, both Laurent families and 28-word central lift verified"
    )
