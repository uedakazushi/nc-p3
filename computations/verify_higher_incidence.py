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
    topology(tags, closed, faces)


def topology(tags, closed, faces):
    """Order by specialization. Verify every deletion on the induced subposet."""
    def reduce_space(order, nodes, image=None):
        nodes = set(nodes)
        if image is not None:
            image.update({x: x for x in nodes})
        while True:
            for x in sorted(nodes, key=lambda name: (name == "C", name)):
                lower = (nodes & order[x]) - {x}
                upper = {y for y in nodes - {x} if x in order[y]}
                targets = {y for y in lower if lower <= order[y]}
                targets.update(y for y in upper if all(y in order[z] for z in upper))
                if targets:
                    if image is not None:
                        for z in image:
                            if image[z] == x:
                                image[z] = min(targets)
                    nodes.remove(x)
                    break
            else:
                return {x: (order[x] & nodes) - {x} for x in nodes}

    cycle = dict(Q={"QPB", "QPCW"}, B={"QPB", "BCW"}, C={"QPCW", "BCW"})
    core = {**cycle, **{x: set() for x in "QPB QPCW BCW a b c d e t".split()}}
    supports = set(tags.values())
    coarse = {x: {y for y in supports if set(x) <= set(y)} for x in supports}
    for order in (closed, coarse):
        assert reduce_space(order, order) == core
        assert reduce_space(order, set(order) - {"W"}) == core

    pair_split = set()
    assert len(faces) == 116
    for word in faces:
        done = reduce_space(closed, {x for x in tags if set(word) <= set(tags[x])})
        assert done and not any(done.values())
        if len(done) > 1:
            assert len(done) == 2
            pair_split.add(word)
    assert pair_split == {"NP", "QNP", "LNP", "LQNP"}
    for word in supports:
        done = reduce_space(closed, {x for x in tags if tags[x] == word})
        if word == "LQSE":
            triangle = {"K" + k: set(ds) for k, ds in mergers.items()}
            assert done == {**triangle, "D12": set(), "D13": set(), "D*": set()}
        elif word in ("QE", "QSE"):
            assert len(done) == 3 and not any(done.values())
        else:
            assert len(done) == 1
    print("PASS: 64 and 53 points, with and without W-only; 116 closed and 53 exact cases")

    # All unions of the nine components in the large connected piece.
    image = {}
    reduce_space(closed, closed, image)
    totals = Counter()
    for size in range(1, 10):
        for chosen in combinations("LQNPSEBCW", size):
            w = set(chosen)
            nodes = {x for x in tags if w.intersection(tags[x])}
            done = reduce_space(closed, nodes)
            outer = "B" in w and bool(w & set("CW")) and bool(w & set("LQP"))
            inner = {"N", "P"} <= w and not w & set("LQ")
            high = {x for x in done if done[x]}
            low = set(done) - high
            assert all(done[x] <= low for x in high)
            totals[len(done)] += 1
            if outer and inner:
                assert len(done) == 8
                assert len(high & {"C", "W"}) == 1
                tip, = high & {"C", "W"}
                assert {x: done[x] for x in high} == {
                    "B": {"BCW", "QNPB"}, tip: {"BCW", "QPCW"},
                    "QN": {"QNPB", "low"}, "QP": {"QNPB", "QPCW", "low"}}
                assert image["QN"] == image["QP"] == image["low"] == "Q"
                high.remove("QN")
                low.remove("low")
            if outer:
                # Composite: inclusion of a six-point subspace, then global retraction.
                points = high | low
                assert len(points) == 6 and {image[x] for x in points} == set("QBC") | {
                    "QPB", "QPCW", "BCW"}
                for x in points:
                    assert {image[y] for y in done[x] & points} == core[image[x]]
            elif inner:
                assert len(high) == len(low) == 2 and all(done[x] == low for x in high)
                assert all(image[x] == "Q" for x in high)
            else:
                assert not high and len(done) in (1, 2)
    assert totals == {1: 290, 2: 33, 4: 20, 6: 156, 8: 12}
    print("Union cores and inclusion maps:", sorted(totals.items()))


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
