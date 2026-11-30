"""Exceptional residual and mark saturation at two intersecting rank-one lines."""

from itertools import permutations, product

from verify_sectional_seventeen_genus_three_triple_root import chain_profiles


def add(*classes):
    return tuple(map(sum, zip(*classes)))


def neg(cls):
    return tuple(-x for x in cls)


def intersection(a, b):
    return a[0]*b[0]-sum(x*y for x, y in zip(a[1:], b[1:]))


M, *E = [tuple(int(i == j) for i in range(9)) for j in range(9)]
H = add(M, M, M, M, *(neg(e) for e in E))
P = add(M, M, M, *(neg(e) for e in E[:5]))
for i, j, k in permutations(range(5), 3):
    for end in range(5, 8):
        B = add(M, neg(E[i]), neg(E[j]), neg(E[k]))
        fixed1 = add(M, M, *(neg(E[a]) for a in range(8) if a not in (j, k, end)))
        fixed2 = add(M, E[i], neg(E[j]), neg(E[end]))
        residual = add(H, *map(neg, (B, E[end], fixed1, fixed2)))
        assert residual == add(E[j], neg(E[end]))
        assert [intersection(cls, residual) for cls in (B, E[end], P, H)] == [1, 1, 1, 0]

for profile in chain_profiles(5, 3):
    for root in product(*(range(old+new+1) for old, new in profile)):
        if sum(root) not in (3, 4) or sum(min(l, a) for l, (a, b) in zip(root, profile)) != 3:
            continue
        ends = [b-a+l for (a, b), l in zip(profile, root)]
        if any(d < 0 or (b == 0 and d) for d, (a, b) in zip(ends, profile)):
            continue
        outside = [(a, b) for (a, b), l, end in zip(profile, root, ends)
                   if a and b and l == 0 and end == 0]
        if len(outside) >= 2:
            assert outside == [(1, 1), (1, 1)]
        assert not any(a == 0 and b >= 2 for a, b in profile)
        assert sum(a >= 2 and b == 0 for a, b in profile) <= 1
        assert all(l == a for (a, b), l in zip(profile, root) if b == 0)

counts = [(lines, isolated, exc) for lines, isolated, exc in product(range(7), range(14), range(2))
          if lines+isolated+exc == 20]
assert counts == [(6, 13, 1)]
print("PASS: nodal residual, disjoint conductor attachments, pure-chain bounds and exceptional mark count")
