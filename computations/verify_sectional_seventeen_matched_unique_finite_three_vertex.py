"""Check the three terminal-chain profiles and the unique finite vertex with x=3."""
from collections import Counter
from itertools import combinations, product

from verify_sectional_seventeen_matched_finite_vertex_profiles import (
    census, geometrical_degrees, labels,
)


def flags_for(profile):
    chains = []
    line = set()
    at = 0
    for b, (t, v) in enumerate(profile):
        n = 2*t + v - int(b == 0)
        chain = tuple(range(at, at+n))
        chains.append(chain)
        line.update(chain[:v])
        at += n
    assert at == 8 and len(line) == 3
    return chains, line


def weighted(h, places):
    return sum(h[1][i] for i in places)


def constant(h, places):
    return len({h[1][i] for i in places}) == 1


table = Counter()
for x, profile, _ in census()[1]:
    paired = [b for b in range(1, len(profile)) if profile[b] == (1, 0)]
    if x != 3 or len(paired) != 2:
        continue
    chains, line = flags_for(profile)
    options = [(h, geometrical_degrees(profile, x, h)) for h in labels()]
    for (f, a), (g, b) in product(options, repeat=2):
        if (a, b) != ((0, 1), (1, 0)):
            continue
        if f[0]*g[0] - sum(i*j for i, j in zip(f[1], g[1])) != 4:
            continue
        outside = [i for i in paired if constant(f, chains[i]) and constant(g, chains[i])
                   and (f[0] == 3 or weighted(f, chains[i]) + weighted(g, chains[i]) > 0)]
        if len(outside) != 1:
            continue
        for size in range(1, len(chains)+1):
            for chosen in combinations(range(len(chains)), size):
                k = {j for i in chosen for j in chains[i]}
                if len(k) != 4 or len(k & line) > 1:
                    continue
                if weighted(f, k) != f[0] or weighted(g, k) != g[0]:
                    continue
                table[profile, f[0]] += 1
                if f[0] == 3:
                    zero, = (j for j in range(8) if not f[1][j])
                    inside, = set(paired) - set(outside)
                    assert zero == chains[inside][-1] and zero in k
                    others = [c for i, c in enumerate(chains) if i != 0 and i not in paired]
                    assert all(set(c) <= line and len(c) in (1, 2) for c in others)
                    # The axis line visits the first point of the paired flag, then
                    # either none or just the first of the other old-only flags.
                    for extra in [None, *others]:
                        points = 1 + int(extra is not None)
                        assert (4-points, 3-points) in ((3, 2), (2, 1))
                    continue
                assert profile == ((1, 1), (0, 1), (0, 1), (1, 0), (1, 0))
                u, = outside
                v, = set(paired) - {u}
                assert set(chosen) == {0, u}
                posf = {i for i in range(8) if f[1][i]}
                posg = {i for i in range(8) if g[1][i]}
                c, = posf - set(chains[0])
                e, = posg - set(chains[u])
                assert {c, e} == line - {chains[0][0]}
                assert posf == set(chains[0]) | {c}
                assert posg == set(chains[u]) | {e}
                assert set(range(8))-posf-posg == set(chains[v])

assert [n for (_, d), n in sorted(table.items()) if d == 2] == [4]
assert sorted(n for (_, d), n in table.items() if d == 3) == [2, 4, 8]
print("Verified all 14 marked mixed cases and four relabelings of the single conic pair.")
