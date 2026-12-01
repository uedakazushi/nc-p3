"""Necessary lattice profiles for a finite unramified noncoplanar vertex."""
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


if __name__ == "__main__":
    counts, survivors, by_type = census()
    expected = {
        (2, ()): 8, (2, ((2, 2), (2, 3))): 10, (2, ((2, 3),)): 4,
        (3, ()): 8, (3, ((2, 2),)): 3, (3, ((2, 2), (3, 2))): 3,
        (3, ((3, 2),)): 5,
    }
    assert dict(counts) == expected
    assert len(survivors) == 25
    print("profile histogram:", sorted(counts.items()))
    print("number of profiles supporting each pair of degrees:", sorted(by_type.items()))
    print("surviving profiles:", len(survivors))
    for profile in survivors:
        print(profile)
