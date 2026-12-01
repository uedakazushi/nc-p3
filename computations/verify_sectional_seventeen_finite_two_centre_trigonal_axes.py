"""Test trigonal centre flags and off-plane mark bounds for finite two-centre vertices."""
from collections import Counter, defaultdict
from itertools import product
from verify_sectional_seventeen_matched_finite_vertex_profiles import (
    census, geometrical_degrees, labels,
)
from verify_sectional_seventeen_matched_finite_vertex_pencil_contacts import allowed_chains

by_kind = defaultdict(set)
profiles_per_kind = defaultdict(set)
counts = Counter()
for x, profile, _ in census()[1]:
    if x != 2:
        continue
    chains = [(t, v-int(i == 0)) for i, (t, v) in enumerate(profile)]
    kind = tuple(sorted(p for p in chains if p != (0, 0)))
    options = [h for h in labels() if geometrical_degrees(profile, 2, h) == (1, 0)]
    for first, second in product(options, repeat=2):
        if first[0] != 2:
            continue
        if first[0]*second[0] - sum(a*b for a, b in zip(first[1], second[1])) != 4:
            continue
        counts_by_chain = []
        offset = 0
        for t, eps in chains:
            length = 2*t+eps
            k = first[1][offset:offset+length].count(0)
            counts_by_chain.append((k, t, eps, length))
            offset += length
        assert offset == 8
        if any(t and k not in (0, n) for k, t, eps, n in counts_by_chain):
            continue
        required = [
            sum(k for k, t, eps, n in counts_by_chain),
            sum(min(k, t+eps) for k, t, eps, n in counts_by_chain),
            sum(min(k, t) for k, t, eps, n in counts_by_chain),
            sum(min(k, eps) for k, t, eps, n in counts_by_chain),
        ]
        if required != [5, 3, 2, 1]:
            continue
        complete = all(k in (0, n) for k, t, eps, n in counts_by_chain)
        bound = allowed_chains(profile, first, second)
        if bound < 1 + int(complete):
            continue
        by_kind[kind].add((complete, second[0]))
        profiles_per_kind[kind].add(profile)
        counts[complete, second[0]] += 1

expected = {
    ((0, 1), (0, 1), (1, 0), (1, 0), (1, 0)): {(True, 2), (True, 3)},
    ((0, 1), (1, 0), (1, 0), (1, 1)): {(True, 3)},
    ((0, 2), (1, 0), (1, 0), (1, 0)): {(False, 3)},
    ((0, 2), (1, 0), (2, 0)): {(False, 3)},
}
assert dict(by_kind) == expected
assert all(len(rows) == 2 for rows in profiles_per_kind.values())
assert counts == {(True, 2): 24, (True, 3): 14, (False, 3): 8}
print("Verified 8 of 14 profiles with one integral trigonal carrier, and no pair.")
