"""Verify both residual divisor identities in the smooth cubic plane lattice."""

from itertools import combinations

def dot(a, b):
    return a[0]*b[0] - sum(x*y for x, y in zip(a[1:], b[1:]))

def add(a, b, k=1):
    return tuple(x+k*y for x, y in zip(a, b))

P = (3, *([-1]*6))
lines = [(0, *[int(i == j) for j in range(6)]) for i in range(6)]
lines += [(1, *[-int(i in a) for i in range(6)]) for a in combinations(range(6), 2)]
lines += [(2, *[-int(i != j) for j in range(6)]) for i in range(6)]
for ell in lines:
    f = add(P, ell, -1)
    J = add(add(P, P), ell)
    projected = add(J, f, -1)
    target = add(P, ell)
    assert (dot(J, f), dot(J, ell), dot(projected, ell), dot(target, target)) == (6, 1, -1, 4)
    assert add(projected, ell, -1) == target
    assert add(add(target, target), ell, -1) == J
for a, b in combinations(lines, 2):
    if dot(a, b):
        continue
    other = [l for l in lines if dot(l, a) == dot(l, b) == 0]
    transversals = [l for l in lines if dot(l, a) == dot(l, b) == 1]
    assert all(sum(dot(l, t) for t in transversals) == 3 for l in other)
print("Verified degree-four contraction model and three-centre transversal incidence")
assert [n for n in range(5) if 1 <= 4-n <= 3 and n <= 4-n] == [1, 2]
assert 2*(4-2)+2 > 5
assert 2*2+1+1+1 == 7
from itertools import combinations_with_replacement

partitions = {p for n in range(2, 5) for p in combinations_with_replacement((1, 2, 3), n)
              if sum(p) == 4}
assert partitions == {(1, 3), (2, 2), (1, 1, 2), (1, 1, 1, 1)}
assert all(1+m > 4-m for m in range(2, 5))
from itertools import permutations, product

low_defect = []
for n in product(range(4), repeat=5):
    if 2*n[0]+sum(n[1:]) != 8:
        continue
    if sum(i*(i-1)//2 for i in n) <= 1:
        low_defect.append(n)
assert low_defect == [(2, 1, 1, 1, 1)]

# In a quadrilateral the three centres would have to be distinct vertices.
vertices = [{i, (i+1) % 4} for i in range(4)]
assert not any(all(2*int(line in p)+int(line in u)+int(line in v) == 2
                   for line in range(4))
               for p, u, v in permutations(vertices, 3))

def centre_profiles(degrees):
    """Necessary incidence profiles; u and v are unordered in the output."""
    count = len(degrees)
    line_mask = sum(1 << i for i, degree in enumerate(degrees) if degree == 1)
    profiles = set()
    for centres in product(range(1 << count), repeat=5):
        p, o, s, u, v = centres
        if not p or o & line_mask or s & ~o:
            continue
        containing = [[bool(mask & (1 << i)) for mask in centres] for i in range(count)]
        if any(2*degree != sum(row)+row[0] for degree, row in zip(degrees, containing)):
            continue
        limit = 2 if count == 2 else 1
        if any(sum(a and b for a, b in zip(first, second)) > limit
               for first, second in combinations(containing, 2)):
            continue
        multiplicities = tuple(mask.bit_count() for mask in centres)
        if sum(n*(n-1)//2 for n in multiplicities) < 2:
            continue
        profiles.add(multiplicities[:3]+tuple(sorted(multiplicities[3:])))
    return sorted(profiles)

for degrees, expected_count in [((1, 3), 1), ((2, 2), 6), ((1, 1, 2), 4)]:
    profiles = centre_profiles(degrees)
    assert len(profiles) == expected_count
    print(f"{degrees}: candidate (p,o,s,u,v) multiplicities {profiles}")
