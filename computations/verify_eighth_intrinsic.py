"""Order-eight simple and one-double cases from rotation, growth and minors.
No input tables. Reuse exact arithmetic for masks and four-window certificates.
"""

from itertools import product, permutations, combinations
from flint import fmpz_mat
from collections import Counter
from verify_order_sixteen_support import rotate, normalized_ideal, verify
from verify_external_eighth_images import certificate
import sympy as sp
from sympy.polys.matrices import DomainMatrix
import subprocess


def data(x):
    W = []
    I = {}
    for v in product(range(4), repeat=4):
        if sum(x[a] for a in v) % 8 or v != min(rotate(v)):
            continue
        if v[:2] == v[2:] and (x[v[0]] + x[v[1]]) % 8:
            continue
        if len(set(v)) == 1:
            continue
        h = 0
        for w in rotate(v):
            assert w not in I or I[w] == (len(W), h % 8)
            I[w] = len(W), h % 8
            h += 4 + x[w[-1]]
        W.append(v)
    return W, I


def choices(x, ranks):
    W, I = data(x)
    pairs = [
        [v for v in product(range(4), repeat=2) if sum(x[a] for a in v) % 8 == k]
        for k in range(8)
    ]

    def idx(w):
        return 1 << I[w][0] if w in I else 0

    blocks = [(pairs[k], pairs[-k], r) for k, r in zip((0, 2, 4), ranks) if r]
    forbid = 0
    for i, v in enumerate(W):
        if any(
            not ranks[{0: 0, 2: 1, 6: 1, 4: 2}[sum(x[j] for j in t[:2]) % 8]]
            for t in rotate(v)
        ):
            forbid |= 1 << i
        if x[0] == x[1] and v[0] == 1 and v[1] == v[2] == v[3]:
            forbid |= 1 << i
    masks = [m for m in range(1 << len(W)) if not m & forbid]
    print(x, ranks, len(W), len(masks))
    # For a normalizing diagonal twist choose H=diag(1,z^a,z^b,z^c), z primitive 16th root,
    # fourth powers ±1, ±i. Require the common top exponent to be 2 mod 4.
    kill = set()
    for h in product(range(16), repeat=3):
        for k in (2, 6, 10, 14):
            kill.add(
                sum(
                    1 << j
                    for j, v in enumerate(W)
                    if sum(((0,) + h)[i] for i in v) % 16 == k
                )
            )
    kill = sorted(kill, key=int.bit_count, reverse=True)
    kill = [k for j, k in enumerate(kill) if not any(k & u == k for u in kill[:j])]
    masks = [m for m in masks if not any(m & k == m for k in kill)]
    print("after twist", len(masks))

    def cycle(mask):
        edges = []
        for a, b, d in blocks:
            for u, v in [(a, b), (b, a)]:

                def ok(U):
                    if d == 1:
                        return any(mask & idx(i + j) for i in U for j in v)
                    vs = [{j for j in v if mask & idx(i + j)} for i in U]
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

    def ok(m):
        E = {a[:2] for i, w in enumerate(W) if m >> i & 1 for a in rotate(w)}
        return all(
            {(i, i), (i, j), (j, i)} & E for i, j in permutations(range(4), 2)
        ) and not cycle(m)

    masks = [m for m in masks if ok(m)]
    print("cycles", len(masks))

    def eqs(ro, co, d):
        for u, v in product(combinations(ro, d), combinations(co, d)):
            L = []
            for p in permutations(range(d)):
                k = 4 * sum(p[i] > p[j] for i, j in combinations(range(d), 2))
                ids = []
                for i, a in enumerate(u):
                    if a + v[p[i]] not in I:
                        break
                    t, h = I[a + v[p[i]]]
                    k += h
                    ids.append(t)
                else:
                    L.append((sum(1 << i for i in set(ids)), tuple(sorted(ids)), k % 8))
            yield L

    eq = [a for u, v, d in blocks for a in eqs(u, v, d + 1)]
    patterns = []
    for m in masks:
        l = [[a for a in p if a[0] & m == a[0]] for p in eq]
        if any(len(v) == 1 for v in l):
            continue
        binoms = set()
        for a in l:
            if len(a) == 2:
                (_, u, i), (_, v, j) = a
                vec = [u.count(k) - v.count(k) for k in range(len(W))]
                binoms.add(tuple(vec + [(4 + j - i) % 8]))
        if binoms:
            h = fmpz_mat(list(binoms)).hnf()
            if any(
                all(h[i, j] == 0 for j in range(len(W))) and h[i, len(W)] % 8
                for i in range(h.nrows())
            ):
                continue
        patterns.append(m)
    print("patterns", len(patterns), Counter(m.bit_count() for m in patterns))
    for m in patterns:
        print(m, " ".join("".join(map(str, w)) for j, w in enumerate(W) if m >> j & 1))
    return W, I, patterns, eq


def two_planes():
    W, I = data((1, 1, 5, 5))
    rows = sorted({tuple(v.count(i) for i in range(4)) for v in W})
    assert len(rows) == 16

    def bits(S):
        return sum(1 << rows.index(v) for v in S)

    twists = {
        bits([v for v in rows if sum(t * i for t, i in zip((0,) + h, v)) % 16 == 2])
        for h in product(range(16), repeat=3)
    }
    exceptions = set()
    for k in range(1, 4):
        for s in combinations(rows, k):
            if fmpz_mat(s).rank() != k or fmpz_mat([*s, (1, 1, 1, 1)]).rank() != k:
                continue
            S = frozenset(v for v in rows if fmpz_mat([*s, v]).rank() == k)
            if not any(bits(S) & t == bits(S) for t in twists):
                exceptions.add(S)
    model = ((0, 1, 0, 3), (0, 3, 0, 1), (1, 0, 1, 2), (1, 2, 1, 0))
    assert exceptions == {
        frozenset(tuple(v[i] for i in a + b) for v in model)
        for a in permutations((0, 1))
        for b in permutations((2, 3))
    }
    assert len(exceptions) == 4
    assert (I[(1, 1, 3, 1)][1] - I[(1, 1, 1, 3)][1]) % 8 == 3
    assert (I[(3, 3, 3, 1)][1] - I[(3, 3, 1, 3)][1]) % 8 == 1
    print("Two planes: four possible row spaces, one up to swaps.")


def finite_stabilizer():
    """Residual finite projective group in multiplicity (2,2)."""
    from verify_nakayama_support_bound import positive

    x = (1, 1, 5, 5)
    W, _ = data(x)
    A = {tuple(v.count(i) for i in range(4)) for v in W}
    determinants = {abs(int(fmpz_mat(s).det())) for s in combinations(A, 4)}
    assert determinants == {0, 8, 16, 24, 32, 40, 48, 56, 64, 72, 80}
    pairs = list(product(range(4), repeat=2))
    for p in (3, 5, 7, 8):
        residual = []
        for h in product(range(p), repeat=4):
            if p == 8:
                if h[0] or not any(t % 2 for t in h):
                    continue
            elif not any(h):
                continue
            if any(
                tuple(t * i % p for i in h) < h
                for t in range(3 if p == 8 else 2, p, 2 if p == 8 else 1)
            ):
                continue
            for chi in (range(0, 8, 2) if p == 8 else [0]):
                rows = [v for v in A if sum(a * b for a, b in zip(v, h)) % p == chi]
                if len(rows) < 4 or fmpz_mat(rows).rank() != 4:
                    continue
                capacities = []
                for k in range(p):
                    a = sum(
                        (i // 2 == j // 2 and (h[i] + h[j]) % p == k) for i, j in pairs
                    )
                    b = sum(
                        (i // 2 != j // 2 and (h[i] + h[j] + k - chi) % p == 0)
                        for i, j in pairs
                    )
                    capacities.append(max(1, min(a, b)))
                for rs in product(*(range(c) for c in capacities)):
                    if sum(rs) != 3:
                        continue
                    if p != 8:
                        xx = [p * t + 8 * i for t, i in zip(x, h)]
                        rr = [2 * p + 8 * k for k, j in enumerate(rs) for _ in range(j)]
                        if not positive(8 * p, xx, rr + [-i for i in rr]):
                            continue
                    residual.append((h, rs))
        if p == 3:
            assert {h for h, rs in residual} == {
                a + b for a in permutations((0, 1)) for b in permutations((0, 2))
            }
            assert all(rs == (1, 1, 1) for h, rs in residual)
        else:
            assert not residual
        print("Projective orders:", p, len(residual))


def double():
    cases = [
        ((1, 1, 3, 5), (0, 2, 2)),
        ((1, 1, 3, 7), (2, 1, 2)),
        ((1, 1, 5, 7), (2, 2, 0)),
    ]
    for (x, r), count in zip(cases, (3, 0, 7)):
        W, I, patterns, eq = choices(x, r)
        assert len(patterns) == count
        if not count:
            continue
        c = 3 if x[2] == 3 else 2

        def bit(v):
            return 1 << I[tuple(v) + (c,)][0]

        for m in patterns:
            assert m & bit((0, 0, 0))
            if not m & bit((1, 1, 1)):
                assert all(
                    m & bit(v) for v in product(range(2), repeat=3) if sum(v) in (1, 2)
                )


def walsh(W, I, m, ideal):
    """Recover every coefficient from the saturated ideal. Check the two roots simultaneously."""
    active = [i for i in range(len(W)) if m >> i & 1]
    verify(ideal, "print(reduce(s^2+z^3,G));print(vdim(G));", ["0", "2"])
    # Normal forms are linear in s. Use the field generator v of order 16.
    commands = "".join(f"print(reduce(v{i},G));" for i in active)
    out = subprocess.run(
        ["Singular", "-q"],
        input=ideal + commands + "quit;\n",
        capture_output=True,
        text=True,
        check=True,
    )
    vals = [l for l in out.stdout.splitlines() if l and not l.startswith("//")]
    assert len(vals) == len(active)
    v, z, s = sp.symbols("v z s")
    K = sp.QQ.cyclotomic_field(16)

    def evaluate(expr):
        value = K.zero
        for a in sp.Poly(expr, v, domain=sp.QQ).all_coeffs():
            value = value * K.unit + K.convert(a)
        return value

    coeff = {}
    for i, t in zip(active, vals):
        p = sp.sympify(t.replace("^", "**"), locals={"s": s, "z": z})
        assert p.free_symbols <= {s, z} and sp.degree(p, s) <= 1
        coeff[i] = evaluate(p.subs({z: v**2, s: v**7}))
        assert coeff[i]

    def entry(w):
        j, h = I.get(w, (-1, 0))
        return coeff.get(j, K.zero) * K.unit ** (2 * h)

    L = list(product(range(4), repeat=2))
    F = DomainMatrix([[entry(a + b) for b in L] for a in L], (16, 16), K)
    assert F.rank() == 6
    R = F.rref()[0].to_list()[:6]
    assert len(R) == 6

    def polynomial(a):
        return str(
            sum(sp.Rational(c) * v**i for i, c in enumerate(reversed(a.to_list())))
        )

    result = certificate(
        dict(
            mode="quantum_limit",
            edge_flags=True,
            cyclotomic_order=16,
            root_symbol="v",
            weights=[3, 2, -3, -2],
            prime=97,
            root_residue=8,
            relations=[[polynomial(a) for a in row] for row in R],
        )
    )
    print(result)


def simple():
    x = (1, 3, 5, 7)
    for r, expected in [
        ((2, 2, 0), [23141]),
        ((0, 2, 2), [51411]),
        ((2, 1, 2), [4027, 11963, 51192, 59128]),
    ]:
        W, I, patterns, eq = choices(x, r)
        assert patterns == expected
        if len(patterns) == 4:
            orbit = set()
            for a in x:
                perm = [x.index((i * a) % 8) for i in x]
                orbit.add(
                    sum(
                        1 << I[tuple(perm[i] for i in w)][0]
                        for j, w in enumerate(W)
                        if patterns[0] >> j & 1
                    )
                )
            assert orbit == set(patterns)
        m = patterns[0]
        ideal = normalized_ideal(W, eq, m).replace("z^8", "z^4")
        if len(patterns) == 4:
            walsh(W, I, m, ideal)
        else:
            verify(ideal, "print(vdim(G));", ["1"])
            # Reorder the intrinsic two-plane construction by increasing exponent.
            delta = 0 if r[0] else 4
            perm = [x.index(i % 8) for i in (1, 5, delta - 1, delta - 5)]
            words = [(0, 0, 0, 1), (0, 1, 1, 1), (2, 2, 2, 3), (2, 3, 3, 3)]
            words += [(a, a + 2, b + 2, b) for a, b in product(range(2), repeat=2)]
            assert sum(1 << I[tuple(perm[j] for j in w)][0] for w in words) == m


if __name__ == "__main__":
    assert __debug__
    from verify_nakayama_support_bound import eighth_check

    assert eighth_check() == {
        ((1, 1, 1, 5), (0, 3, 0)),
        ((1, 1, 5, 5), (0, 3, 0)),
        ((1, 1, 3, 5), (0, 2, 2)),
        ((1, 1, 3, 7), (2, 1, 2)),
        ((1, 1, 5, 7), (2, 2, 0)),
        ((1, 3, 5, 7), (2, 2, 0)),
        ((1, 3, 5, 7), (0, 2, 2)),
        ((1, 3, 5, 7), (2, 1, 2)),
    }
    two_planes()
    finite_stabilizer()
    simple()
    double()
    print("PASS: simple and one-double eighth spectra.")
