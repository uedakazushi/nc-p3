"""Exclude full top support rank in every Nakayama eigenbasis, order 16.
Run with python-flint and Singular 4.4.1. No external relation data.
"""

import subprocess
from itertools import product, combinations, permutations
from collections import Counter
from flint import fmpz_mat

types = [((1, 1, 5, 9), 1), ((1, 1, 5, 13), 2), ((1, 1, 9, 13), 2), ((1, 5, 9, 13), 1)]


def rotate(v):
    return [v[-k:] + v[:-k] for k in range(4)]


def data(x, r):
    W = [
        v
        for v in product(range(4), repeat=4)
        if sum(x[a] for a in v) % 16 == 0 and min(rotate(v)) == v
    ]
    assert all(len(set(rotate(v))) == 4 for v in W)
    idx = {}
    for i, v in enumerate(W):
        h = 0
        for w in rotate(v):
            idx[w] = i, h % 16
            h += 8 + x[w[-1]]

    def rows(k):
        return [
            v for v in product(range(4), repeat=2) if sum(x[a] for a in v) % 16 == k
        ]

    return W, [(rows(k), rows(16 - k), rank) for k, rank in [(2, r), (6, 3 - r)]], idx


def word(v):
    return "".join(map(str, v))


def checks(x, r):
    W, B, I = data(x, r)
    ro, co, rank = next(z for z in B if z[2] == 1)
    R, C, _ = next(z for z in B if z[2] == 2)
    memo = lambda v: 1 << I[v][0]
    rank1 = 0
    for a in ro:
        for b in co:
            rank1 |= memo(a + b)

    def bitsets(n):
        return range(1, 1 << n)

    def sub(a, m):
        return [s for j, s in enumerate(a) if m >> j & 1]

    def uni(l):
        t = 0
        for v in l:
            t |= v
        return t

    # A rank-one matrix has rectangular nonzero support.
    rectangles = set()
    for u, v in product(bitsets(len(ro)), bitsets(len(co))):
        s = uni(memo(a + b) for a in sub(ro, u) for b in sub(co, v))
        if all(
            bool(s & memo(a + b)) == bool(u >> i & 1 and v >> j & 1)
            for i, a in enumerate(ro)
            for j, b in enumerate(co)
        ):
            rectangles.add(s)
    missing = [1 << i for i in range(len(W)) if not rank1 >> i & 1]
    subsets = [0]
    for a in missing:
        subsets += [s | a for s in subsets]
    candidates = []

    # Store mask, monomial and phase for every signed term of each minor.
    def eqs(ro, co, d):
        for u, v in product(combinations(ro, d), combinations(co, d)):
            L = []
            for p in permutations(range(d)):
                k = 8 * sum(p[i] > p[j] for i, j in combinations(range(d), 2))
                ids = []
                for i, a in enumerate(u):
                    t, h = I[a + v[p[i]]]
                    k += h
                    ids.append(t)
                L.append((uni(1 << i for i in ids), tuple(sorted(ids)), k % 16))
            yield L

    eq = list(eqs(ro, co, 2)) + list(eqs(R, C, 3))

    weights = [tuple(v.count(i) for i in range(4)) for v in W]

    def test(mask):
        if x[0] == x[1]:
            if mask >> W.index((1, 2, 2, 2) if x[2] == 5 else (1, 2, 2, 3)) & 1:
                return False
            A = [
                (a + b, c, d) for i, (a, b, c, d) in enumerate(weights) if mask >> i & 1
            ]
            if not A or fmpz_mat(A).rank() < 3:
                return False
        if fmpz_mat([w for i, w in enumerate(weights) if mask >> i & 1]).rank() < 4:
            return False
        return True

    for s, t in product(rectangles, subsets):
        mask = s | t
        if test(mask):
            candidates.append(mask)
    print("init", x, len(candidates))

    # A row essential for attaining the target rank forces a monomial relation.
    def cycle(mask):
        edges = []
        for a, b, d in B:
            for u, v in [(a, b), (b, a)]:

                def ok(U):
                    if d == 1:
                        return any(mask & memo(i + j) for i in U for j in v)
                    vs = [{j for j in v if mask & memo(i + j)} for i in U]
                    vs = [c for c in vs if c]
                    return len(vs) >= 2 and len(set.union(*vs)) >= 2

                if not ok(u):
                    return True
                for i in u:
                    if not ok([a for a in u if a != i]):
                        edges.append(i)
        active = set(range(4))
        for _ in range(4):
            active = {a for a, b in edges if b in active}
        return bool(active)

    candidates = [m for m in candidates if not cycle(m)]
    print("cycles", len(candidates))
    patterns = []
    for m in candidates:
        l = [[a for a in p if a[0] & m == a[0]] for p in eq]
        if any(len(v) == 1 for v in l):
            continue
        binoms = set()
        for a in l:
            if len(a) == 2:
                (_, u, i), (_, v, j) = a
                vec = [u.count(k) - v.count(k) for k in range(len(W))]
                binoms.add(tuple(vec + [(8 + j - i) % 16]))
        if binoms:
            h = fmpz_mat(list(binoms)).hnf()
            if any(
                all(h[i, j] == 0 for j in range(len(W))) and h[i, len(W)] % 16
                for i in range(h.nrows())
            ):
                continue
        # No two-letter quotient may have only a possible square relation.
        E = {a[:2] for i, w in enumerate(W) if m >> i & 1 for a in rotate(w)}
        if all({(i, i), (i, j), (j, i)} & E for i, j in permutations(range(4), 2)):
            patterns.append(m)
    print("remain", len(patterns), Counter(m.bit_count() for m in patterns))
    for m in sorted(patterns):
        print(m, " ".join(word(w) for w in sub(W, m)))
    return set(patterns), W, eq, I


def normalized_ideal(W, eq, m):
    """Make four independent orbit coefficients 1. Invert the whole support."""
    active = [j for j in range(len(W)) if m >> j & 1]
    basis = []
    for i in active:
        rows = [[W[t].count(j) for j in range(4)] for t in basis + [i]]
        if fmpz_mat(rows).rank() > len(basis):
            basis.append(i)
    assert len(basis) == 4
    syms = ["v%s" % i for i in active]
    gens = ["s*" + "*".join(syms) + "-1", *["v%s-1" % i for i in basis]]
    for poly in eq:
        terms = [
            "z^%s*%s" % (k, "*".join("v%s" % i for i in u))
            for b, u, k in poly
            if b & m == b
        ]
        if terms:
            gens.append("+".join(terms))
    return (
        "ring R=(0,z),(" + ",".join(syms) + ",s),dp;minpoly=z^8+1;"
        "option(redSB);ideal I=" + ",".join(gens) + ";ideal G=std(I);"
    )


def verify(ideal, commands, expected):
    response = subprocess.run(
        ["Singular", "-q"],
        input=ideal + commands + 'print("verified");quit;\n',
        capture_output=True,
        text=True,
        check=True,
    )
    lines = [
        t.strip()
        for t in response.stdout.splitlines()
        if t.strip() and not t.startswith("//")
    ]
    assert lines == expected + ["verified"], response


def cubic(x, I, m):
    """All ordered contractions times one letter on either side, by total weight."""
    result = ""

    def coeff(w):
        j, h = I.get(w, (-1, 0))
        return "z^%d*v%d" % (h, j) if j >= 0 and m >> j & 1 else "0"

    for k in range(1, 16, 2):
        words = [
            v for v in product(range(4), repeat=3) if sum(x[a] for a in v) % 16 == k
        ]
        if not words:
            continue
        c = []
        for a, b, d in product(range(4), repeat=3):
            if (x[a] - x[b] - x[d]) % 16 == k:
                c.append([coeff((b, d) + v[:2]) if v[-1] == a else "0" for v in words])
                c.append([coeff((b, d) + v[1:]) if v[0] == a else "0" for v in words])
        name = "T%d" % k
        result += f"matrix {name}[{len(c)}][{len(words)}]=" + ",".join(sum(c, [])) + ";"
        result += f"{name}=reduce({name},G);print(rank({name}));"
    return result


def low_rank(k, W):
    rows = {tuple(v.count(j) for j in range(4)) for v in W}
    special = []
    for size in (1, 2, 3):
        for subset in combinations(rows, size):
            if not all(map(any, zip(*subset))):
                continue
            d = int(fmpz_mat(subset).snf()[size - 1, size - 1])
            if d == 0 or d % 4:
                continue
            assert d == 4 and size == 3
            if k == 2:
                assert fmpz_mat([(a + b, c, d) for a, b, c, d in subset]).rank() < 3
                continue
            assert k in (1, 3)
            assert all(fmpz_mat([*subset, v]).rank() == 4 for v in rows - set(subset))
            shape = {(1, 3, 0, 0), (1, 1, 2, 0), (1, 0, 1, 2)}
            assert any(
                {tuple(v[j] for j in perm) for v in subset} == shape
                for perm in permutations(range(4))
            )
            special.append(subset)
    assert len(special) == [0, 2, 0, 4][k]


def certify():
    for k, (x, r) in enumerate(types):
        patterns, W, eq, I = checks(x, r)
        low_rank(k, W)
        if k < 3:
            grouped = set(
                (4 - v.count(2) - v.count(3), v.count(2), v.count(3)) for v in W
            )
            assert len(grouped) == 3
            for d in (1, 2):
                for rows in combinations(grouped, d):
                    assert int(fmpz_mat(rows).snf()[d - 1, d - 1]) in (1, 2)
        if k == 0:
            assert patterns == {16511, 17363, 17391, 17404, 17407, 24559, 24572, 24575}
            # A shear can eliminate 0123 if 1123 is present.
            for m in patterns:
                if m >> 10 & 1:
                    assert m >> 2 & 1
                    continue
                assert not any(m >> j & 1 for j in (10, 11, 12))
                ideal = normalized_ideal(W, eq, m)
                var = lambda j: "v%d" % j if m >> j & 1 else "0"
                # Derivatives of 0023 and 0203 in the direction 1 -> 1+h*0.
                assert I[(1, 0, 2, 3)] == (7, 9) and I[(1, 2, 0, 3)] == (8, 6)
                d0 = var(2) + "-z*" + var(7)
                d4 = var(5) + "+z^6*" + var(8)
                if m == 17404:
                    assert not m & 1 and m >> 4 & 1
                    verify(
                        ideal,
                        f"print(reduce({d0},G));ideal J=I,{d4};print(reduce(1,std(J)));",
                        ["0", "0"],
                    )
                else:
                    assert m & 1
                    verify(ideal, f"ideal J=I,{d0};print(reduce(1,std(J)));", ["0"])
        elif k in (1, 2):
            # 0003 is forced, so a nonconstant cubic in the shear is impossible.
            assert len(patterns) == (9 if k == 1 else 2)
            assert all(m & 1 for m in patterns)
            (m,) = [m for m in patterns if not m >> W.index((1, 1, 1, 3)) & 1]
            assert m == (2047 if k == 1 else 17407)
            assert all(
                m >> W.index(v) & 1
                for v in [
                    (0, 0, 1, 3),
                    (0, 1, 0, 3),
                    (0, 0, 3, 1),
                    (0, 1, 1, 3),
                    (0, 1, 3, 1),
                    (0, 3, 1, 1),
                ]
            )
        else:
            assert patterns == {15679, 48575, 65504, 65528}
            for m in patterns:
                ideal = normalized_ideal(W, eq, m)
                if m in (48575, 65528):
                    verify(ideal, "print(reduce(1,G));", ["0"])
                else:
                    # All orbit coefficients reduce to constants in Q(z).
                    active = [i for i in range(len(W)) if m >> i & 1]
                    commands = "".join("print(deg(reduce(v%d,G)));" % i for i in active)
                    ranks = [11, 11, 10, 10] if m == 15679 else [10, 10, 11, 11]
                    assert sum(ranks) < 44
                    verify(
                        ideal,
                        commands + cubic(x, I, m),
                        ["0"] * len(active) + list(map(str, ranks)),
                    )
    print("PASS: order sixteen excluded in full support rank in every eigenbasis.")


if __name__ == "__main__":
    assert __debug__
    certify()
