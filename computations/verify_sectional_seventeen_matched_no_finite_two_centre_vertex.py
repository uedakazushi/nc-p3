"""Exhaust the positive components of a pair of conic axis divisors for a finite two-centre vertex."""
from collections import Counter
from itertools import combinations_with_replacement, product
from verify_sectional_seventeen_matched_finite_vertex_profiles import census, geometrical_degrees, labels
H = (4, (1,) * 8)
K = (-3, (-1,) * 8)
ZERO = (0, (0,) * 8)

def add(a, b):
    return (a[0] + b[0], tuple((x + y for x, y in zip(a[1], b[1]))))

def scale(n, a):
    return (n * a[0], tuple((n * x for x in a[1])))

def sub(a, b):
    return add(a, scale(-1, b))

def inter(a, b):
    return a[0] * b[0] - sum((x * y for x, y in zip(a[1], b[1])))

def chi(curve):
    return -(inter(curve, curve) + inter(K, curve)) // 2

def exc(i):
    return (0, tuple((-int(k == i) for k in range(8))))

def marking(profile):
    """Recover old common sites, line sites and ordered input chains."""
    old = []
    line = []
    chains = []
    for b, (t, v) in enumerate(profile):
        eps = v - int(b == 0)
        length = 2 * t + eps
        start = len(old)
        chains.append(tuple(range(start, start + length)))
        old.extend((int(k < t + eps) for k in range(length)))
        line.extend((int(k < eps) for k in range(length)))
    assert len(old) == 8
    return ((3, tuple(old)), (1, tuple(line)), chains)

def candidate_divisors(profile, F, J):
    """Enumerate the plane part, contracted predecessors and finite horizontal cycle."""
    P, L, chains = marking(profile)
    G = sub(H, F)
    opposite = sub(H, J)
    prior = [(a, b) for ids in chains for a, b in zip(ids, ids[1:])]
    planar = {1: [], 2: []}
    lengths = [len(ids) for ids in chains]
    for deg in [1, 2]:
        for used in product(*(range(n + 1) for n in lengths)):
            c = (deg, tuple((int(k < w) for w, ids in zip(used, chains) for k in range(len(ids)))))
            if inter(H, c) < 0 or inter(L, c) < 0 or inter(P, c) < 0:
                continue
            if inter(H, c) == 0 and (inter(L, c) != 0 or inter(opposite, c) != 0):
                continue
            planar[deg].append(c)
    possibilities = [[c] for c in planar[2]]
    possibilities += [[c, d] for c, d in combinations_with_replacement(planar[1], 2) if c == d or inter(c, d) >= 0]
    for plane in possibilities:
        plane_sum = ZERO
        for c in plane:
            plane_sum = add(plane_sum, c)
        vertical = []
        terminals = []
        ok = True
        for b, ids in enumerate(chains):
            delta = 0
            for k, i in enumerate(ids):
                delta += plane_sum[1][i] - G[1][i]
                if delta < 0:
                    ok = False
                if k < len(ids) - 1:
                    vertical.append(delta)
                else:
                    terminals.append(delta)
                    if b == 0 and delta:
                        ok = False
        if not ok:
            continue
        comps = [c for c in plane if inter(H, c) > 0]
        for ids, w in zip((h for h in chains if h), terminals):
            comps.extend([exc(ids[-1])] * w)
        A = ZERO
        for c in comps:
            A = add(A, c)
        if inter(H, A) != 3 or inter(L, A) != 1 or inter(opposite, A) != 2:
            continue
        if any((inter(L, c) != inter(J, c) for c in comps)):
            continue
        if chi(A) + inter(P, A) < 4:
            continue
        zlist = [(c, 1) for c in plane if inter(H, c) == 0]
        zlist += [(sub(exc(i), exc(j)), n) for (i, j), n in zip(prior, vertical) if n]
        torsion_budget = inter(P, G) - 3
        for weights in product(*(range(n + 1) for c, n in zlist)):
            z = ZERO
            for w, (c, n) in zip(weights, zlist):
                z = add(z, scale(w, c))
            if inter(sub(P, G), z) + (inter(z, z) - inter(K, z)) // 2 > torsion_budget:
                ok = False
                break
        if ok:
            yield (plane, tuple(vertical), tuple(terminals), comps, A)

def tail_lower_bound(profile, F, chains):
    """Minimum number of sections supported on paired common-to-dedicated tails."""
    answer = 0
    for b, ((t, v), ids) in enumerate(zip(profile, chains)):
        n = len(ids)
        h = sum((F[1][i] for i in ids))
        a = t + v - int(b == 0)
        answer += min(h, a, n - h, t)
    return answer

def capacity(profile, chains, F, J, vertical):
    """Upper bound for exceptional marks outside both axes and the conductor."""
    answer = 0
    idx = 0
    for b, ((t, v), ids) in enumerate(zip(profile, chains)):
        vv = vertical[idx:idx + max(0, len(ids) - 1)]
        idx += len(vv)
        if not b or not t or v or any(vv):
            continue
        first = sum((F[1][i] for i in ids))
        second = sum((J[1][i] for i in ids))
        if first in (0, len(ids)) and second in (0, len(ids)) and first + second:
            answer += 1
    return answer

def exceptional(F, J, L, parts):
    """Test the degree-one block in condition (2) of the proof."""
    for i, c in enumerate(parts):
        if parts.count(c) != 1:
            continue
        if (inter(H, c), inter(L, c), inter(J, c), inter(F, c)) != (1, 1, 1, 2):
            continue
        if all((inter(H, a) == inter(F, a) for j, a in enumerate(parts) if j != i)):
            return True
    return False
hist = Counter()
for x, profile, _ in census()[1]:
    if x != 2:
        continue
    P, L, chains = marking(profile)
    pencils = [F for F in labels() if F[0] == 2 and geometrical_degrees(profile, 2, F) == (1, 0) and (tail_lower_bound(profile, F, chains) <= inter(P, sub(H, F)) - 3)]
    for i, F in enumerate(pencils):
        for J in pencils[:i]:
            if inter(F, J) != 4:
                continue
            for u, v in product(candidate_divisors(profile, F, J), candidate_divisors(profile, J, F)):
                if any((a * b for a, b in zip(u[1], v[1]))) or any((a * b for a, b in zip(u[2], v[2]))):
                    continue
                if any((inter(a, b) < 0 for a, b in product(u[0], v[0]))):
                    continue
                cap = capacity(profile, chains, F, J, [a + b for a, b in zip(u[1], v[1])])
                if cap == 0:
                    continue
                assert inter(P, sub(H, F)) == inter(P, sub(H, J)) == 3
                assert inter(F, u[4]) == inter(J, v[4]) == 4
                bad = int(exceptional(F, J, L, u[3])) + int(exceptional(J, F, L, v[3]))
                hist[cap, bad] += 1
assert all(12 - capacity + 4 - exceptional_axes >= 14
           for capacity, exceptional_axes in hist)
assert hist == {(1, 1): 48, (1, 0): 46, (2, 0): 12}
print('labelled divisor choices by exterior capacity and exceptional axes', hist)
