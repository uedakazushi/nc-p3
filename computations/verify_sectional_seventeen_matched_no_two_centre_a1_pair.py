"""Enumerate conic axis divisors sharing exactly the exceptional A1 predecessor."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product

from verify_sectional_seventeen_matched_no_finite_two_centre_vertex import (
    H, candidate_divisors, capacity, census, exc, geometrical_degrees, inter,
    labels, marking, sub, tail_lower_bound,
)


@lru_cache(None)
def axis_divisors(profile, pencil, other):
    return list(candidate_divisors(profile, pencil, other))


def surviving_pairs():
    for x, profile, _ in census()[1]:
        if x != 2:
            continue
        P, L, chains = marking(profile)
        predecessors = [(a, b) for sites in chains for a, b in zip(sites, sites[1:])]
        pencils = [F for F in labels() if F[0] == 2
                   and geometrical_degrees(profile, x, F) == (1, 0)
                   and tail_lower_bound(profile, F, chains) <= inter(P, sub(H, F)) - 3]
        for F, J in combinations(pencils, 2):
            if inter(F, J) != 4:
                continue
            for idx, sites in enumerate(chains):
                if not idx or profile[idx] != (1, 0):
                    continue
                a, b = sites
                if any(M[1][a] != M[1][b] for M in (F, J)):
                    continue
                V = sub(exc(a), exc(b))
                pos = predecessors.index(sites)
                for left, right in product(axis_divisors(profile, F, J), axis_divisors(profile, J, F)):
                    vleft, vright = left[1], right[1]
                    if vleft[pos] != 1 or vright[pos] != 1:
                        continue
                    if any(i != pos and l*r for i, (l, r) in enumerate(zip(vleft, vright))):
                        continue
                    if any(l*r for l, r in zip(left[2], right[2])):
                        continue
                    if any(inter(l, r) < 0 for l, r in product(left[0], right[0])):
                        continue
                    cap = capacity(profile, chains, F, J, [l+r for l, r in zip(vleft, vright)])
                    if not cap:
                        continue
                    assert cap == 1
                    assert inter(sub(sub(H, F), V), sub(sub(H, J), V)) == 0
                    assert inter(left[4], V) == inter(right[4], V) == 2
                    assert F[1][a] + J[1][a] == 1
                    assert inter(P, sub(H, F)) == inter(P, sub(H, J)) == 3
                    yield profile, P, L, V, left, right


counts = Counter()
for profile, P, L, V, left, right in surviving_pairs():
    counts[profile] += 1
    split, = [axis for axis in (left, right) if len(axis[0]) == 2]
    K, K_again = split[0]
    assert K == K_again and inter(K, K) == -2
    U, = [c for c in split[3] if c != K]
    assert split[3].count(K) == 2 and U[0] == 0
    assert (inter(H, K), inter(P, K), inter(H, U), inter(P, U)) == (1, 0, 1, 1)
    assert inter(K, U) == inter(L, U) == inter(K, V) == 1
assert counts == {
    ((0, 1), (0, 1), (0, 1), (1, 0), (1, 0), (1, 0)): 24,
    ((0, 2), (0, 1), (1, 0), (1, 0), (1, 0)): 12,
}
print('36 labelled cases force 2K+U on a split axis, with the same fixed-column contradiction.')
