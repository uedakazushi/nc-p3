"""Exact binary actions on the 15 simple-object choices at Igusa tangent nodes."""
from collections import Counter
from itertools import combinations

if __package__:
    from .verify_ore_levelcover import EDGES, SYM, OMEGA, binary_span, bilinear, vector
else:
    from verify_ore_levelcover import EDGES, SYM, OMEGA, binary_span, bilinear, vector


# Write each matching as a subset of the fifteen edges.
MATCHINGS = tuple(frozenset(m) for m in combinations(range(15), 3)
                  if len({i for e in m for i in EDGES[e]}) == 6)
PENTADS = tuple(p for p in combinations(MATCHINGS, 5)
                if len(frozenset().union(*p)) == 15)
# Discard the scalar sign by forcing the first off-diagonal entry to vanish.
FORMS = tuple(b for b in range(1 << len(SYM)) if not b & (1 << SYM.index((0, 1))))
V = tuple(map(vector, EDGES))


def word(f):
    return sum(f(x) << j for j, x in enumerate(V))


def switches(b, pentad):
    result = 0
    for m in pentad:
        for j in m:
            i, k = sorted(m - {j})
            result |= bilinear(b, V[i], V[k]) << j
    return result


def linear_words():
    return {word(lambda x: (x & a).bit_count() % 2) for a in range(16)}


def refinement(x):
    return sum(((x >> i) & (x >> j) & 1) for i, j in combinations(range(4), 2)) % 2


def functor_words():
    linear = linear_words()
    q = word(refinement)
    return linear | {x ^ q for x in linear}


def parity_projection(w, pentad):
    return sum((sum((w >> j) & 1 for j in m) % 2) << i
               for i, m in enumerate(pentad))


def kernels():
    functors = functor_words()
    outputs = []
    for p in PENTADS:
        images = {b: switches(b, p) for b in FORMS}
        signed = {b for b, w in images.items() if w in functors}
        projective = {b for b, w in images.items() if not parity_projection(w, p)}
        assert signed == projective
        assert {parity_projection(w, p) for w in images.values()} == {
            i for i in range(32) if i.bit_count() % 2 == 0}
        outputs.append((len(set(images.values())), len(set(images.values()) & functors),
                        signed))
    return outputs


def intersections():
    groups = [k for _, _, k in kernels()]
    return tuple(Counter(len(set.intersection(*s)) for s in combinations(groups, i))
                 for i in (1, 2, 3))


def residual():
    frequencies = Counter()
    for b in FORMS:
        if any(bilinear(b, x, x) for x in V):
            continue
        moved = set()
        for m in MATCHINGS:
            i, j, k = sorted(m)
            if bilinear(b, V[i], V[j]):
                moved.add(m)
        counts = Counter(j for m in moved for j in m)
        assert all(x == 2 for x in counts.values())
        frequencies[len(moved), len(counts)] += 1
    return frequencies


def ratio_span():
    # Product over the three nodes of a matching leaves the twelve cross edges.
    all_edges = (1 << 15) - 1
    counts = Counter()
    for p in PENTADS:
        rows = []
        for m in p:
            matching_mask = sum(1 << j for j in m)
            products = 0
            for j in m:
                x, y = [EDGES[k] for k in sorted(m - {j})]
                products ^= sum(1 << EDGES.index(tuple(sorted((i, k)))) for i in x for k in y)
            assert products == (all_edges ^ matching_mask)
            rows.append(matching_mask)
        counts[len(binary_span(r ^ rows[0] for r in rows))] += 1
    return counts


if __name__ == "__main__":
    print(len(PENTADS), len(MATCHINGS), len(FORMS), OMEGA)
    print(residual(), ratio_span(), intersections())
