"""Recheck conic/line membership sums, reserving the cusp center in both curves."""
from verify_sectional_seventeen_quartic_vertex_base_profiles import multiplicity_profiles


def permitted(profile, conic_sum, line_sum, cusp):
    profile = list(profile)
    if cusp:
        if (1, 0) not in profile:
            return False
        profile.remove((1, 0))
    # A pair of bit masks represents the two strict-transform membership lists.
    required = sum(1 << i for i, (_, n) in enumerate(profile) if n == 2)
    masks = []
    for mask in range(1 << len(profile)):
        if mask & required != required:
            continue
        points = [p for i,p in enumerate(profile) if mask & (1 << i)]
        masks.append((mask, sum(m for m,n in points), sum(n for m,n in points)))
    conic = [v for v,m,n in masks if (m,n) == (conic_sum-int(cusp), 8)]
    line = [v for v,m,n in masks if (m,n) == (line_sum-int(cusp), 4)]
    return any((a & b).bit_count() <= 2-int(cusp) for a in conic for b in line)


survivors = {}
for c, b, cusp in ((10,4,False), (9,5,False), (10,5,False), (10,5,True)):
    survivors[c,b,cusp] = set()
    for profile in multiplicity_profiles(5):
        genus = 6 - sum(m*(m-1)//2 for m,n in profile)
        if genus <= 3 and permitted(profile,c,b,cusp):
            survivors[c,b,cusp].add((genus,profile))
three = survivors[10,4,False]
assert len(three) == 3 and all(g == 3 for g,_ in three)
assert survivors[10,5,False] == three
assert survivors[9,5,False] - three == {(2, ((0,1),(1,0),(1,1),(1,1),(1,1),(2,2),(3,2)))}
assert three <= survivors[9,5,False]
assert survivors[10,5,True] == {(3, ((0,1),(1,0))+((1,1),)*7+((3,2),))}
print("PASS: one-fixed direction profiles, cusp center and unique remaining genus-three cluster")
