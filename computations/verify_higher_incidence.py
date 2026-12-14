"""Exact residue limits and exhaustive consequences of the geometric incidence table."""

from collections import Counter
from itertools import combinations, permutations
import sympy as sp


def collisions():
    x, y, s = sp.symbols("x y s")
    for r in [sp.Rational(2, 3), sp.Integer(-2), sp.Rational(3, 2)]:
        square = x**2 + 2 * s * x * y if r == sp.Rational(3, 2) else (x + s * y) ** 2
        F = 1 + r * s * x + sp.binomial(r, 2) * s**2 * square
        h = 2 * sp.binomial(r, 2) * x * y - sp.binomial(r, 3) * x**3
        assert h.coeff(x, 3) and h.coeff(y)
        for u in (x, y):
            diff = sp.diff(F, u) * (1 + s * x) - r * F * sp.diff(1 + s * x, u)
            assert (
                sp.expand(diff - s**3 * sp.diff(h, u))
                .as_poly(s)
                .rem(sp.Poly(s**4, s))
                .is_zero
            )
    ratios = {"D13": (-1, 2), "D12": (-4, -2), "D*": (-3, 2), "A": (2, 2)}
    sums = {"D13": -1, "D12": 6, "D*": 1, "A": -4}
    tri = {"12": (-4, 3, 3, -2), "23": (-4, 1, 1, 2), "13": (-1, -3, 2, 2)}
    for name, v in tri.items():
        assert not sum(v)
        assert all(sum(pair) for i in (1, 2, 3) for pair in combinations(v, i))
        result = set()
        for j in range(3):
            den = -v[j] - v[-1]
            ratio = sorted(sp.Rational(a, den) for a in (v[j], v[-1]))
            (key,) = [
                k
                for k in ratios
                if ratio == sorted(sp.Rational(a, sums[k]) for a in ratios[k])
            ]
            result.add(key)
        assert result == set(mergers[name]) | ({"A"} if name == "13" else set())
    print("Collision identities and all two-line mergers: OK")


mergers = {"12": ("D12", "D*"), "23": ("D13", "D12"), "13": ("D13", "D*")}
facets = "LQNPSE LQNPB LQPCW BCW Mh Mt a b c d e".split()
alphabet = "LQNPSEBCWMhtabcde"
rules = "LP:Q LN:Q NP:Q NS:LQ NE:LQP PE:LQ LE:Q LC:Q QW:PC PC:QW LB:QNP LW:QPC QB:P NPB:Q BC:W NSE:P NPS:E".split()


def ordered(xs):
    return "".join(c for c in alphabet if c in xs)


def expand(word):
    a = set(word)
    while True:
        old = a.copy()
        for rule in rules:
            left, right = rule.split(":")
            if a >= set(left):
                a.update(right)
        if old == a:
            return ordered(a)


def incidence():
    faces = {
        ordered(q)
        for f in facets
        for i in range(1, len(f) + 1)
        for q in combinations(f, i)
    }
    table = dict(
        BW=73,
        CW=63,
        LQ=59,
        LS=59,
        NB=61,
        PB=66,
        PS=59,
        PW=66,
        QC=61,
        QE=[58] * 3,
        QN=60,
        QP=61,
        QS=59,
        SE=58,
        BCW=61,
        LQC=58,
        LQE=[57, 56, 56, 56],
        LQN=58,
        LQP=58,
        LQS=58,
        QNP=[57, 59],
        QPB=60,
        QPS=58,
        QSE=[57] * 3,
        LQNP=[56, 57],
        LQNS=57,
        LQPE=57,
        LQPS=57,
        LQSE=[56] * 4,
        QNPB=59,
        QPCW=60,
        LQNPB=57,
        LQNPE=56,
        LQPCW=57,
        LQPSE=56,
        LQNPSE=55,
        Mh=58,
        Mt=58,
    )
    table.update(
        dict(
            zip(
                alphabet,
                [60, 62, 62, 67, 63, 59, 74, 64, 75, 59, 65, 60, 59, 60, 60, 60, 60],
                strict=True,
            )
        )
    )
    assert set(table) == {expand(w) for w in faces}
    assert Counter(map(len, faces)) == dict(enumerate([17, 30, 36, 24, 8, 1], 1))
    # Generic points of distinct irreducible pieces, labelled by exact support.
    tags = {w: w for w, d in table.items() if isinstance(d, int)}
    dim = {w: table[w] for w in tags}
    for k in mergers:
        for name, tag, d in [("R", "QE", 58), ("T", "QSE", 57), ("K", "LQSE", 56)]:
            tags[name + k] = tag
            dim[name + k] = d
    tags.update(Z="QNP", U2="LQPSE", low="LQNPSE")
    dim.update(Z=57, U2=55, low=54)
    for key in ("D12", "D13", "D*"):
        tags[key] = "LQSE"
        dim[key] = 55
    assert len(tags) == 64
    assert Counter(map(len, set(tags.values()))) == dict(
        enumerate([17, 16, 9, 6, 4, 1], 1)
    )

    def locus(w):
        return {k for k, v in tags.items() if set(w) <= set(v)}

    closed = {w: locus(w) for w in tags if w in table}
    closed["Z"] = locus("QNP") - locus("B")
    closed["low"] = {"low"}
    closed["U2"] = {"low", "U2"}
    for k, pair in mergers.items():
        for key in pair:
            closed[key] = {key, "low"}
        closed["K" + k] = {"K" + k, "U2", "low", *pair}
        if k == "13":
            closed["K" + k].add("LQNPSE")
        closed["T" + k] = {"T" + k} | closed["K" + k] | locus("PSE")
        closed["R" + k] = {"R" + k} | closed["T" + k] | locus("PE")
    for p, subset in closed.items():
        assert p in subset and subset <= locus(tags[p])
        assert all(closed[q] < subset and dim[q] < dim[p] for q in subset - {p})

    def pieces(subset):
        return {p for p in subset if not any(p != q and p in closed[q] for q in subset)}

    counts = Counter()
    first = set()
    for w in faces:
        assert locus(w) == locus(expand(w))
        ans = table[expand(w)]
        parts = pieces(locus(w))
        first.update(parts)
        assert sorted(dim[p] for p in parts) == sorted(
            ans if isinstance(ans, list) else [ans]
        ), w
        counts[len(w), len(parts)] += 1
    assert len(first) == 59
    assert Counter(
        {n: sum(counts[i, n] for i in range(3, 7)) for n in range(1, 5)}
    ) == {1: 62, 2: 3, 3: 1, 4: 3}
    reached = set(alphabet)
    while True:
        more = set().union(
            *(pieces(closed[i] & closed[j]) for i, j in combinations(reached, 2))
        )
        if more <= reached:
            break
        reached.update(more)
    assert reached == set(tags)
    for i, j in combinations(closed, 2):
        common = closed[i] & closed[j]
        assert common == set().union(*(closed[p] for p in pieces(common)))
    print(
        "Nonempty intersections by arity and component count:", sorted(counts.items())
    )
    print(
        "Exact supports, initial pieces, all iterated pieces:",
        len(set(tags.values())),
        len(first),
        len(reached),
    )


def period_examples():
    weights = sorted(
        set(permutations((2, 0, -1, -1))) | set(permutations((1, 1, -1, -1)))
    )
    b = [3, 2, 1, 1, 3, 2, 2, 3, 1] + [0] * 9
    for support, positive in [
        ([2, 17], [1, 0, 1, 0]),
        ([0, 3, 6], [-1, 0, 0, 0]),
        ([0, 1, 3, 6], [-1, 0, 0, 0]),
    ]:
        mat = sp.Matrix([weights[i] for i in support])
        assert min(mat * sp.Matrix(positive)) > 0
        edges = {tuple(j for j, u in enumerate(weights[i]) if u == -1) for i in support}
        assert edges == (
            {(0, 1), (2, 3)} if len(support) == 2 else {(0, 1), (0, 2), (0, 3)}
        )
        assert mat.rank() == min(3, len(support))
        if len(support) == 4:
            relation = sp.Matrix([4, -3, -2, 1])
            assert (mat.T * relation).is_zero_matrix
            assert relation.dot([b[i] for i in support]) == 6
    print("Exact primitive supports and periods: OK")


if __name__ == "__main__":
    collisions()
    incidence()
    period_examples()
