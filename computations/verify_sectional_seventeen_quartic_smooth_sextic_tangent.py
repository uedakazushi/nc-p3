"""Enumerate all sextic budgets for a smooth residual tangent conic at the planar pencil."""
from functools import lru_cache
from verify_sectional_seventeen_quartic_vertex_base_profiles import admits_curve_membership

pairs = [(m, n) for m in range(6) for n in range(3) if m or n]


@lru_cache(None)
def fill(start, m2, n2, mn):
    if (m2, n2, mn) == (0, 0, 0):
        return [()]
    profiles = []
    for i in range(start, len(pairs)):
        m, n = pairs[i]
        remaining = m2-m*m, n2-n*n, mn-m*n
        if min(remaining) >= 0:
            profiles.extend(((m, n),) + p for p in fill(i, *remaining))
    return profiles


actual = set()
for p in fill(0, 28, 12, 17):
    genus = 10 - sum(m*(m-1)//2 for m, n in p)
    if 0 <= genus <= 4 and admits_curve_membership(p, 12, 5):
        actual.add((genus, tuple(10*m+n for m, n in p)))
assert actual == {
    (2, (11,11,21,22,31,32)),
    (3, (1,11,11,11,21,21,21,21,32)),
    (3, (10,10,11,21,21,21,22,32)),
    (3, (11,11,11,11,11,11,21,31,32)),
    (4, (10,10,11,11,11,11,11,21,21,21,32)),
    (4, (10,11,11,11,21,21,21,21,21,22)),
}
print("PASS: exactly six sextic profiles for residual smooth conic, including all input weights up to five")

from itertools import combinations_with_replacement


def input_only(square_budget, minimum=1):
    if square_budget == 0:
        yield ()
    for m in range(minimum, 6):
        if m*m <= square_budget:
            for tail in input_only(square_budget-m*m, m):
                yield (m,) + tail


triple = set()
for m in range(6):
    for other in combinations_with_replacement(range(6), 3):
        if 3*m + sum(other) != 17:
            continue
        budget = 28-m*m-sum(a*a for a in other)
        for extra in input_only(budget):
            genus = 10 - sum(a*(a-1)//2 for a in (m,)+other+extra)
            if 0 <= genus <= 4:
                assert sum(max(1-a, 0) for a in other) < m-3
                triple.add((m, other, extra, genus))
assert triple == {(4,(1,1,3),(1,),1), (4,(1,2,2),(1,1,1),2), (5,(0,1,1),(1,),0)}
print("PASS: no triple kernel budget cancels the required excess along the direction line")
