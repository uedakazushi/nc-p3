"""Bound exceptional marks away from the plane of a finite noncoplanar vertex."""
from collections import Counter
from itertools import product
from verify_sectional_seventeen_matched_finite_vertex_profiles import census, geometrical_degrees, labels


def allowed_chains(profile, first, second):
    both_conic = first[0] == second[0] == 2
    pos = 0
    count = 0
    for b, (t,v) in enumerate(profile):
        length = 2*t+v-int(b==0)
        if b and t and not v:
            fm = first[1][pos:pos+length]
            sm = second[1][pos:pos+length]
            constant = len(set(fm)) == len(set(sm)) == 1
            forced_in_plane = both_conic and not any(fm) and not any(sm)
            count += int(constant and not forced_in_plane)
        pos += length
    assert pos == 8
    return count


histogram = Counter()
degree_pairs_removed = Counter()
for x, profile, types in census()[1]:
    wanted = ((1,0),(1,0)) if x == 2 else ((0,1),(1,0))
    choices = [(m,geometrical_degrees(profile,x,m)) for m in labels()]
    bounds = {}
    for (p, pg), (q, qg) in product(choices, repeat=2):
        if (pg,qg) != wanted:
            continue
        if p[0]*q[0]-sum(i*j for i,j in zip(p[1],q[1])) != 4:
            continue
        pair = tuple(sorted((p[0],q[0]))) if x == 2 else (p[0],q[0])
        cap = allowed_chains(profile,p,q)
        bounds[pair] = max(cap,bounds.get(pair,0))
    assert set(bounds) == set(types)
    best = max(bounds.values())
    histogram[x,best] += 1
    if x == 3 and sum(t>0 and v==0 for t,v in profile[1:]) == 2:
        assert best == 1
    for pair, cap in bounds.items():
        degree_pairs_removed[x,pair] += (cap == 0)
assert [[histogram[x,n] for n in range(3)] for x in (2,3)] == [[0,8,6],[7,4,0]]
print("Finite-axis plane exceptional capacities verified:", sorted(histogram.items()))

# The second nonfinite mark on D requires a complete four-position line.
line_rows = {}
for x, profile, _ in census()[1]:
    if x != 3 or sum(t>0 and v==0 for t,v in profile[1:]) != 2:
        continue
    positions, root_positions = [], set()
    offset = 0
    for b, (t,v) in enumerate(profile):
        n = 2*t+v-int(b==0)
        chain = list(range(offset,offset+n))
        positions.append(chain)
        root_positions.update(chain[:v])
        offset += n
    row = set()
    choices = [(m,geometrical_degrees(profile,x,m)) for m in labels()]
    for (p,pg), (q,qg) in product(choices, repeat=2):
        if (pg,qg) != ((0,1),(1,0)) or not allowed_chains(profile,p,q):
            continue
        if p[0]*q[0]-sum(i*j for i,j in zip(p[1],q[1])) != 4:
            continue
        for flags in product((False,True),repeat=len(positions)):
            ids = [i for yes,chain in zip(flags,positions) if yes for i in chain]
            if len(ids) != 4 or len(set(ids) & root_positions) > 1:
                continue
            if any(sum(h[1][i] for i in ids) != h[0] for h in (p,q)):
                continue
            occupied = [b for b,yes in enumerate(flags) if yes]
            if 0 in occupied:
                assert len(occupied)==2 and profile[occupied[1]] == (1,0)
                kind = 'BU'
            else:
                assert [profile[b] for b in occupied] == [(1,0),(1,0)]
                kind = 'UV'
            row.add((p[0],q[0],kind))
    line_rows[profile] = row
first = ((1,1),(0,1),(0,1),(1,0),(1,0))
second = ((1,1),(0,2),(1,0),(1,0))
third = ((1,2),(0,1),(1,0),(1,0))
assert line_rows == {
    first: {(2,2,'BU'),(3,2,'BU'),(3,2,'UV')},
    second: {(3,2,'BU'),(3,2,'UV')},
    third: {(3,2,'UV')},
}
print("Remaining four-centre lines and three families verified.")
