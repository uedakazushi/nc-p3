"""Necessary lattice profiles for the finite unramified two/three-centre window.

The distinguished support comes first; all other nonzero pairs are sorted.
The budgets sum(t_b) = sum(v_b) = 3 give eight input positions.  The allowed
pencil classes have degrees/multiplicities (2; 1^3, 0^5) or (3; 1^7, 0).
The census imposes chain monotonicity, contracted-component and terminal
intersection conditions, and intersection four between the two classes.
It enumerates necessary numerical configurations, not geometric realizations.

Source: sections/sectional_seventeen_matched_finite_vertex_profiles.tex,
cor:sectional-seventeen-unramified-vertex-profile-census.  Verification scripts
own the expected histograms and their additional geometric filters; importing
this module performs no census or manuscript assertions.
"""
from collections import Counter
from itertools import combinations, product


def tails(t, v, floor=(0, 0)):
    if t == v == 0:
        yield ()
        return
    for i in range(t+1):
        for k in range(v+1):
            if (i, k) != (0, 0) and (i, k) >= floor:
                for rest in tails(t-i, v-k, (i, k)):
                    yield ((i, k),) + rest


def profiles():
    for t0 in range(4):
        for v0 in range(1, 4):
            for rest in tails(3-t0, 3-v0):
                parts = ((t0, v0),) + rest
                common = sum(min(t, v) for t, v in parts)
                if common > 2 or common == 2 and v0 > t0:
                    continue
                for x in ([2] if t0 == 0 else [3, 4] if t0 == 1 else [3]):
                    yield x, parts


def labels():
    for degree, positive in [(2, 3), (3, 7)]:
        for places in combinations(range(8), positive):
            yield degree, tuple(int(i in places) for i in range(8))


def geometrical_degrees(parts, x, label):
    degree, mult = label
    idx = 0
    line = degree
    terminal = 0
    for b, (t, v) in enumerate(parts):
        eps = v-int(b == 0)
        length = 2*t+eps
        passes = eps+(x-2)*int(b == 0)
        z = 0
        for k in range(length):
            line -= int(k < passes) * mult[idx]
            z += int(k < passes) - int(t <= k < t+eps)
            assert z >= 0
            last = k+1 == length
            diff = mult[idx] - (0 if last else mult[idx+1])
            if diff < 0 or (z > 0 and not last and diff != 0):
                return None
            if last and z:
                assert b == 0 and x == 3 and z == 1
                terminal = diff
            idx += 1
    assert idx == 8
    return line, terminal


def census():
    counts = Counter()
    surviving_profiles = []
    type_counts = Counter()
    for x, parts in profiles():
        if x > 3:
            continue
        first = (1, 0) if x == 2 else (0, 1)
        second = (1, 0)
        choices = [(label, geometrical_degrees(parts, x, label)) for label in labels()]
        candidates = set()
        for (p, pg), (q, qg) in product(choices, repeat=2):
            if (pg, qg) != (first, second):
                continue
            if p[0]*q[0] - sum(a*b for a, b in zip(p[1],q[1])) != 4:
                continue
            pair = tuple(sorted((p[0], q[0]))) if x == 2 else (p[0], q[0])
            candidates.add(pair)
        counts[x, tuple(sorted(candidates))] += 1
        if candidates:
            surviving_profiles.append((x, parts, sorted(candidates)))
            type_counts.update((x, p) for p in candidates)
    return counts, surviving_profiles, type_counts
