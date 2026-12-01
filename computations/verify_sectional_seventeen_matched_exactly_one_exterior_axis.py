"""Enumerate the shared A1 pair and the four-centre line in the three-centre window."""
from collections import Counter
from itertools import product

from verify_sectional_seventeen_matched_finite_vertex_profiles import (
    census, geometrical_degrees, labels,
)


def chain_data(profile):
    chains = []
    old = set()
    line = set()
    offset = 0
    for b, (t, v) in enumerate(profile):
        eps = v - int(b == 0)
        length = 2*t + eps
        positions = tuple(range(offset, offset+length))
        chains.append(positions)
        old.update(positions[:t+eps])
        line.update(positions[:v])
        offset += length
    assert offset == 8 and len(line) == 3
    return chains, old, line


def tail_bound(profile, chains, pencil):
    cost = 0
    for b, ((t, v), positions) in enumerate(zip(profile, chains)):
        common = t + v - int(b == 0)
        h = sum(pencil[1][j] for j in positions)
        cost += min(h, common, len(positions)-h, t)
    return cost


def constant(pencil, positions):
    return len({pencil[1][j] for j in positions}) == 1


counter = Counter()
for x, profile, _ in census()[1]:
    if x != 3:
        continue
    chains, old, line = chain_data(profile)
    paired = [i for i, (t, v) in enumerate(profile) if i and t and v == 0]
    candidates = [f for f in labels() if f[0] == 2 and
                  tail_bound(profile, chains, f) <= sum(f[1][j] for j in old)-2]
    first = [f for f in candidates if geometrical_degrees(profile, 3, f) == (0, 1)]
    second = [g for g in candidates if geometrical_degrees(profile, 3, g) == (1, 0)]
    for f, g in product(first, second):
        if any(a*b for a, b in zip(f[1], g[1])):
            continue
        allowed = [i for i in paired if constant(f, chains[i]) and constant(g, chains[i])]
        for b in allowed:
            if profile[b] != (1, 0):
                continue
            outside = [i for i in allowed if i != b and
                       (f[1][chains[i][0]] or g[1][chains[i][0]])]
            if not outside:
                continue
            assert len(paired) == 2 and len(outside) == 1
            assert all(h[1][j] == 0 for h in (f, g) for j in chains[b])
            counter[profile] += 1
            choices = []
            for mask in product((False, True), repeat=len(chains)):
                k = {j for use, positions in zip(mask, chains) if use for j in positions}
                if len(k) != 4 or len(k & line) > 1:
                    continue
                if all(sum(h[1][j] for j in k) == 2 for h in (f, g)):
                    choices.append({i for i, included in enumerate(mask) if included})
            if profile[0] == (1, 1):
                assert choices == [{0, outside[0]}]
            else:
                assert profile[0] == (1, 2) and choices == []

assert counter == {
    ((1, 1), (0, 1), (0, 1), (1, 0), (1, 0)): 4,
    ((1, 2), (0, 1), (1, 0), (1, 0)): 2,
}
print("Verified both three-centre profiles and all six labelled four-centre-line checks.")

from verify_sectional_seventeen_matched_exceptional_fibre_budget import rows
counts = Counter((x, data[-1]) for profile, x, data in rows())
assert sum(counts.values()) == 52
assert [sum(n for (j, m), n in counts.items() if j == x and m >= 2)
        for x in (2, 3, 4)] == [20, 4, 4]
assert [counts[x, 2] for x in (2, 3, 4)] == [9, 4, 4]
print('One exterior axis leaves at most 28 profiles, with equality of all mark bounds in 17.')
