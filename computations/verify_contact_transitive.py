"""Rank-eight tuples on the twenty-seven lines, allowing merged critical values."""
from collections import Counter

from cubic_contact_monodromy import ADJ, GENERATORS, ID, group, infinity, inv, orbit

PARTITIONS = ((2, 2, 2, 2), (2, 2, 4), (2, 3, 3), (2, 6), (3, 5), (4, 4))


def compose(a, b):
    return b.translate(a+bytes(229))


def invariants(g):
    # Trace of the projector I/6 + J/18 - N/6 times a permutation.
    f, n, trace = ID, 0, 0
    while True:
        trace += 9+sum(int(i == j)-int(j in ADJ[i]) for i, j in enumerate(f))
        n += 1
        f = compose(g, f)
        if f == ID:
            break
    assert trace % (6*n) == 0
    rank = 6-trace//(6*n)
    unseen = set(ID)
    index = 27
    while unseen:
        index -= 1
        i = next(iter(unseen))
        while i in unseen:
            unseen.remove(i)
            i = g[i]
    return rank, index


def classify(weyl):
    table = {}
    unseen = set(weyl)
    while unseen:
        g = min(unseen)
        cl = orbit(g, lambda x: (compose(a, compose(x, a)) for a in GENERATORS))
        table.update(dict.fromkeys(cl, invariants(g)))
        unseen -= cl
    return table


def representatives(choices, central):
    if len(central) == 1:
        for a in choices:
            yield a, central
        return
    left = set(choices)
    while left:
        a = min(left)
        left.difference_update(compose(compose(h, a), j) for h, j in central)
        yield a, [(h, j) for h, j in central if compose(h, a) == compose(a, h)]


def tuples(parts, target, central, by_rank):
    choices = by_rank[parts[0]]
    if len(parts) == 1:
        if target in choices:
            yield (target,)
        return
    for a, smaller in representatives(choices, central):
        for rest in tuples(parts[1:], compose(inv(a), target), smaller, by_rank):
            yield (a,)+rest


def transitive(gs):
    return len(orbit(0, lambda x: (s[x] for s in gs))) == 27


def group_order(gs):
    # Orbit of an ordered pair of skew lines, then Schreier generators.
    pair = (0, next(i for i in range(1, 27) if i not in ADJ[0]))
    reps = {pair: ID}
    reverse = {pair: ID}
    todo = [pair]
    stab = set()
    for p in todo:
        for s in gs:
            q = (s[p[0]], s[p[1]])
            a = compose(s, reps[p])
            if q not in reps:
                todo.append(q)
                reps[q] = a
                reverse[q] = inv(a)
            else:
                stab.add(compose(reverse[q], a))
    small, gens = {ID}, []
    for g in sorted(stab):
        if g not in small:
            gens.append(g)
            small = group(gens)
    return len(todo)*len(small)


def subdegrees(gs):
    left = set(ID)
    out = []
    while left:
        b = min(left)
        pairs = orbit((0, b), lambda p: ((s[p[0]], s[p[1]]) for s in gs))
        subset = {j for i, j in pairs if i == 0}
        left -= subset
        out.append((len(subset), (b, 0) in pairs))
    return tuple(sorted(out))


def census():
    weyl = group(GENERATORS)
    special = infinity(weyl)
    assert len(weyl) == 51840 and len(special) == 80
    omega = min(special)
    central = [(h, inv(h)) for h in weyl if compose(h, omega) == compose(omega, h)]
    assert len(central) == 648
    table = classify(weyl)
    by_rank = [{x for x, (r, _) in table.items() if r == k} for k in range(7)]
    counts, profiles = Counter(), {}
    for parts in PARTITIONS:
        for gs in tuples(parts, omega, central, by_rank):
            index = sum(table[x][1] for x in gs)
            assert index % 2 == 0
            genus = index//2-17
            if not 1 <= genus <= 7 or not transitive(gs):
                continue
            order = group_order(gs)
            counts[parts, order, genus] += 1
            if order not in (25920, 51840):
                data = subdegrees(gs)
                assert profiles.setdefault(order, data) == data
                assert any(all(compose(g, h) == compose(h, g) for g in gs)
                           for h in special)
    return counts, profiles


if __name__ == "__main__":
    counts, profiles = census()
    for (p, order, genus), n in sorted(counts.items()):
        print(p, order, genus, n)
    print(profiles)
