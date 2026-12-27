"""Exact residue limits and exhaustive consequences of the geometric incidence table.

The incidence words use L, Q, N, P, S, E, B, C, W for Tet, QC, Sk, CP, P_7,
Exc, O_8, Q_{4,2}, Q_30 and M, h, t, a for H_6, Bi_7, X_6, Eq_5.
The pairs b,c and d,e encode the Gaussian and Eisenstein components respectively.
"""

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
# Incidence words use one letter per component. See compare_manuscript for
# their symbols. The Gaussian and Eisenstein pairs are unordered here.
alphabet = "LQNPSEBCWMhtabcde"
# Projective dimension, rational quotient dimension, generic minimal period.
components = {
    "L": (60, 3, 1), "Q": (62, 3, 1), "N": (62, 2, 1),
    "P": (67, 7, 1), "S": (63, 6, 1), "E": (59, 0, 1),
    "W": (75, 15, 4), "B": (74, 14, 2), "C": (64, 4, 2),
    "M": (59, 1, 1), "t": (60, 1, 2), "a": (59, 0, 1),
    "h": (65, 5, 2), "b": (60, 0, 1), "c": (60, 0, 1),
    "d": (59, 0, 1), "e": (59, 0, 1),
}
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
    assert set(components) == set(alphabet)
    table.update({key: value[0] for key, value in components.items()})
    assert Counter(table[key] for key in alphabet) == {
        59: 5, 60: 4, 62: 2, 63: 1, 64: 1, 65: 1, 67: 1, 74: 1, 75: 1}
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
    reached = audit_lattice(tags, closed, dim, pieces, locus)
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
    return table, tags, dim, closed, faces


def audit_lattice(tags, closed, dim, pieces, locus):
    """Compare geometric splitting formulas with the specialization order."""
    def check_pair(i, j, *parts):
        assert pieces(closed[i] & closed[j]) == set(parts), (i, j)

    for i, j in permutations(mergers, 2):
        common, = set(mergers[i]) & set(mergers[j])
        check_pair("K"+i, "K"+j, common, "U2")
        central = ["U2"] + (["LQNPSE"] if j == "13" else [])
        for k in "TR":
            check_pair(k+i, "K"+j, common, *central)
            check_pair(k+i, "T"+j, common, "LQPSE")
        check_pair("R"+i, "R"+j, common, "LQPE")
        check_pair("R"+j, "S", "T"+j)
        check_pair("R"+j, "L", "K"+j, "LQPE")
        check_pair("R"+j, "P", "LQPE")
        check_pair("T"+j, "L", "K"+j, "LQPSE")
        check_pair("T"+j, "P", "LQPSE")
        check_pair("K"+j, "P", *central)
    check_pair("U2", "LQNPSE", "low")
    for key in "LE":
        check_pair("Z", key, "LQNPE")
    check_pair("Z", "S", "LQNPSE")
    check_pair("Z", "B")
    for key in alphabet:
        assert closed[key] == locus(key)

    current = set(alphabet)
    layers = []
    while True:
        extra = set().union(
            *(pieces(closed[i] & closed[j]) for i, j in combinations(current, 2))
        ) - current
        if not extra:
            break
        layers.append(len(extra))
        current.update(extra)
    assert current == set(tags) and layers == [34, 13]
    counts = Counter()
    strict = 0
    for i, j in combinations(closed, 2):
        common = closed[i] & closed[j]
        parts = pieces(common)
        assert common == set().union(*(closed[p] for p in parts))
        counts[len(parts)] += 1
        strict += i in common or j in common
    assert strict == 380
    assert counts == {0: 1150, 1: 786, 2: 64, 3: 8, 4: 8}
    assert Counter(dim.values()) == {
        54: 1, 55: 5, 56: 5, 57: 9, 58: 11, 59: 10, 60: 7, 61: 4, 62: 2,
        63: 2, 64: 1, 65: 1, 66: 2, 67: 1, 73: 1, 74: 1, 75: 1}
    print("Iterated layers, strict inclusions, binary intersections:",
          layers, strict, sorted(counts.items()))
    audit_subfamilies(tags, closed)
    return current


def audit_subfamilies(tags, closed):
    """Only irredundant subfamilies need to be extended."""
    ground = sorted(closed)
    smaller = {(): set(ground)}
    first = {}
    sizes = []
    while smaller:
        layer = {}
        for w, common in smaller.items():
            for x in ground:
                if w and x <= w[-1]:
                    continue
                z = w + (x,)
                meet = common & closed[x]
                if all(u in smaller and smaller[u] != meet for u in combinations(z, len(w))):
                    layer[z] = meet
                    first.setdefault(frozenset(meet), z)
        if not layer:
            break
        sizes.append(len(layer))
        empty = {frozenset(z) for z, meet in layer.items() if not meet}
        if len(sizes) == 3:
            assert empty == {frozenset(("B", i, j)) for i in ("C", "W", "CW")
                             for j in ("L", "Q", "P", "LQ", "LQP", "QP")}
        if len(sizes) == 4:
            assert not empty
            assert set(map(frozenset, layer)) == {
                frozenset(("R12", "R13", "R23", j)) for j in ("S", "LS", "QS", "LQS", "SE")}
            assert all(m == closed["LQPSE"] for m in layer.values())
        smaller = layer
    assert sizes == [64, 1636, 256, 5]
    assert Counter(map(len, first.values())) == {1: 64, 2: 25}
    # Generate the same family using intersections only, without decomposition.
    necessary = set(alphabet) | {"Z", "D12", "D13", "D*"}
    necessary.update(t+i for t in "RK" for i in mergers)
    for y in first:
        larger = [z for z in first if y < z]
        assert (set(closed).intersection(*(set(z) for z in larger)) != y) == (
            y in {frozenset(closed[x]) for x in necessary})
    # Each point has a unique smallest closure. Compare all membership signatures.
    tests = {p: {i for i in closed if p in closed[i]} for p in closed}
    ambiguous = Counter(tags.values())
    assert {s: n for s, n in ambiguous.items() if n > 1} == {
        "QE": 3, "QSE": 3, "LQSE": 6, "LQPSE": 2, "LQNPSE": 2}
    diffs = [tests[p] ^ tests[q] for p, q in combinations(ground, 2)]
    inner = [d for d in diffs if not d.intersection(alphabet)]
    answers = {frozenset(t) for t in combinations(sorted(set.union(*inner)), 3)
               if all(d.intersection(t) for d in inner)}
    assert answers == {frozenset(("R13", "R23", "K12")), frozenset(("R13", "R12", "K23"))}
    isolated = set("abcde")
    for i, j in combinations(alphabet, 2):
        assert tests[i] ^ tests[j] == {i, j}
    for ans in answers:
        for i in alphabet:
            selected = (set(alphabet) - {i}) | ans
            assert all(d & selected for d in diffs) == (i in isolated)
    print("Irredundant families, meets, generators, optimal tests:",
          sizes, len(first), len(necessary), len(answers) * len(isolated))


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


COMPONENT_CODES = {
    r"\mathrm{Tet}": "L", r"\mathrm{QC}": "Q", r"\mathrm{Sk}": "N",
    r"\mathrm{CP}": "P", r"\mathrm{P}_{7}": "S", r"\mathrm{Exc}": "E",
    r"\mathrm{Q}_{30}": "W", r"\mathrm{O}_{8}": "B", r"\mathrm{Q}_{4,2}": "C",
    r"\mathrm{H}_{6}": "M", r"\mathrm{X}_{6}": "t", r"\mathrm{Eq}_{5}": "a",
    r"\mathrm{Bi}_{7}": "h",
    r"\mathrm{G}_{\pm i}": "bc", r"\mathrm{Ei}_{\omega^{\pm1}}": "de",
}


def compare_names(root, families):
    """Match the 17 individual labels, their display order, names and periods."""
    import re

    def tex_rows(stem):
        text = (root / "sections" / (stem + ".tex")).read_text()
        body = text.split(r"\begin{tabular}", 1)[1].split(r"\end{tabular}", 1)[0]
        return [[x.strip() for x in l.split(r"\\", 1)[0].split("&")]
                for l in body.splitlines() if l.startswith(r"$\mathrm{")]

    intro = tex_rows("component_names")
    geometry = tex_rows("geometric_dictionary")
    guide = (root / "research/guides/seventeen-geometries.md").read_text()
    guide = guide.split("## 十七成分の評価", 1)[1].split("\n## ", 1)[0]
    entries = [line.split("|")[1].strip() for line in guide.splitlines()
               if line.startswith(r"| $\mathrm{")]
    # b,c and d,e are the two unordered pairs in the dimension table.
    pairs = {
        r"\mathrm{G}_{\pm i}": (r"\mathrm{G}_{-i}", r"\mathrm{G}_{i}"),
        r"\mathrm{Ei}_{\omega^{\pm1}}": (r"\mathrm{Ei}_{\omega^2}", r"\mathrm{Ei}_{\omega}"),
    }
    symbols = {}
    for group, codes in families.items():
        assert len({components[c] for c in codes}) == 1, group
        symbols.update(zip(pairs.get(group, (group,)), codes, strict=True))
    assert set(symbols.values()) == set(components)
    assert len(symbols) == len(intro) == len(geometry) == len(entries) == 17
    for (sym, code), row, geo, entry in zip(symbols.items(), intro, geometry, entries, strict=True):
        _, m, period = components[code]
        assert row[0] == geo[0] == "$" + sym + "$", sym
        assert int(geo[1]) == m and int(row[4]) == period and row[4] in geo[3].split(","), sym
        text = re.sub(r"\[([^]]+)\]\([^)]+\)", r"\1", entry)
        assert text == row[0] + " " + row[1], (sym, text)
        assert row[2] and row[1].endswith("型")
    assert [row[2] for row in intro[-4:]] == ["Gaussian"] * 2 + ["Eisenstein"] * 2
    print("PASS: 17 names and symbols, generic periods, geometry table and guide")


def compare_manuscript(table, tags, dim, closed, faces, root):
    """Additional source check. The geometric input to the tables is proved in TeX."""
    import re

    def statement(name, key):
        body = (root / "sections" / (name + ".tex")).read_text()
        assert body.count(r"\label{" + key + "}") == 1
        return re.split(r"\\end\{(?:theorem|corollary)\}", body.split(r"\label{" + key + "}")[1])[0]

    def grid(text, spec):
        block = text.split(r"\begin{array}{" + spec + "}", 1)[1].split(r"\end{array}", 1)[0]
        block = re.sub(r"\\(?:toprule|midrule|bottomrule|hline)", "", block)
        for line in block.split(r"\\"):
            if line.strip():
                yield [x.strip() for x in line.split("&")]

    names = COMPONENT_CODES.copy()
    rows = grid(statement("global_as_orbits", "thm:global-component-parameters"), "lrrr")
    assert next(rows) == ["", "d", "m", "p"]
    seen = {}
    for name, d, m, p in rows:
        assert name in names, f"unknown or duplicate component symbol: {name}"
        for key in names.pop(name):
            seen[key] = (int(d), int(m), int(p))
    assert not names and seen == components

    # The dimensions printed for intersections of the original nine components.
    nine = "LQNPSEBCW"
    pairs = grid(statement("negative_walsh", "cor:all-pair-dimensions"), "c|cccccccc")
    assert next(pairs) == ["", *nine[1:]]
    for i, row in zip(nine[:-1], pairs, strict=True):
        assert row[0] == i
        for j, entry in zip(nine[1:], row[1:], strict=True):
            if nine.index(i) >= nine.index(j):
                assert not entry
                continue
            if entry == "-":
                assert i+j not in faces
                continue
            values = []
            for item in entry.split(","):
                if item.isdigit():
                    values.append(int(item))
                else:
                    value, n = re.fullmatch(r"\((\d+)\)_(\d+)", item).groups()
                    values.extend([int(value)] * int(n))
            actual = table[expand(i+j)]
            assert sorted(values) == sorted(actual if isinstance(actual, list) else [actual])

    text = statement("higher_incidence", "thm:higher-incidence-table")
    steps = grid(text, "c|l")
    next(steps)
    parsed = [a+":"+right for right, left in steps for a in left.split(",")]
    assert sorted(parsed) == sorted(rules)
    labels = {}
    for a, b, c, d in grid(text, r"l|l@{\qquad}l|l"):
        for group, value in [(a, b), (c, d)]:
            for word in group.split(","):
                assert word not in labels
                labels[word] = value.replace(" ", "")
    assert labels.keys() == {x for x in table if len(x) >= 2 and set(x) <= set(nine)}
    for word, value in labels.items():
        matches = {x for x in tags if set(word) <= set(tags[x])}
        maxima = {x for x in matches if not any(x != y and x in closed[y] for y in matches)}
        if value.isdigit():
            assert maxima == {word} and dim[word] == int(value)
        else:
            expected = set()
            for term in value.split(r"\cup"):
                if term in {"K", "R", "T"}:
                    expected.update(term + k for k in mergers)
                else:
                    expected.add(term)
            assert maxima == expected, (word, maxima, expected)
    # Independent support search, including the empty intersections.
    bits = {x: 1 << i for i, x in enumerate(alphabet)}
    masks = [sum(bits[c] for c in w) for w in set(tags.values())]
    expected = {sum(bits[c] for c in w) for w in faces}
    assert {s for s in range(1, 1 << len(alphabet))
            if any(s & m == s for m in masks)} == expected
    print("PASS: 17 triples, pair grid, implications, decomposition grid, all 131071 subsets")


if __name__ == "__main__":
    import argparse
    from pathlib import Path

    parser = argparse.ArgumentParser()
    parser.add_argument("--tables", action="store_true", help="compare with the current manuscript")
    args = parser.parse_args()
    collisions()
    data = incidence()
    period_examples()
    if args.tables:
        root = Path(__file__).resolve().parents[1]
        compare_manuscript(*data, root)
        compare_names(root, COMPONENT_CODES)
