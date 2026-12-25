"""E7 subsystems controlling octads over singular quartics.

The first 28 root pairs are coordinate differences, the remaining 35 half
roots contain index zero. A closed set is grown one root pair at a time.
All operations, including ranks, use integers or exact rationals.
"""
from collections import Counter, deque
from functools import lru_cache
from itertools import combinations

import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form


def signless(v):
    t = tuple(v)
    return max(t, tuple(-i for i in t))


def difference(i, j):
    return tuple(2*int(i == h)-2*int(j == h) for h in range(8))


PAIRS = list(combinations(range(8), 2))
ROOTS = ([difference(i, j) for i, j in PAIRS] +
         [tuple(2*int(h in s)-1 for h in range(8))
          for s in combinations(range(8), 4) if 0 in s])
NUMBER = {v: i for i, v in enumerate(ROOTS)}
GRAM = [[sum(a*b for a, b in zip(x, y))//4 for x in ROOTS] for y in ROOTS]
REFLECT = [[NUMBER[signless(b-m*a for a, b in zip(x, y))]
            for m, y in zip(row, ROOTS)] for x, row in zip(ROOTS, GRAM)]
SIMPLE = [NUMBER[difference(i, i+1)] for i in range(6)] + [28]
COORDS = sp.Matrix(ROOTS)[:, :7]*sp.Matrix([ROOTS[i][:7] for i in SIMPLE]).inv()
assert all(x.is_Integer for x in COORDS)
COORDS = sp.Matrix(COORDS.tolist())


def enlarge(old, root):
    pending = {root}
    done = set(old)
    while pending:
        i = pending.pop()
        pending.update(REFLECT[i][j] for j in done if REFLECT[i][j] not in done)
        done.add(i)
    return frozenset(done)


def act(subsystem, word):
    return frozenset(word[i] for i in subsystem)


@lru_cache(maxsize=1)
def subsystems():
    queue = deque([frozenset()])
    known = set(queue)
    representatives = []
    while queue:
        old = queue.popleft()
        representatives.append(old)
        for i in range(63):
            if i in old:
                continue
            new = enlarge(old, i)
            if new in known:
                continue
            queue.append(new)
            known.add(new)
            orbit = [new]
            while orbit:
                vertex = orbit.pop()
                for j in SIMPLE:
                    t = act(vertex, REFLECT[j])
                    if t not in known:
                        orbit.append(t)
                        known.add(t)
    return len(known), tuple(representatives)


def type_of(subsystem):
    nodes = set(subsystem)
    types = []
    while nodes:
        connected = {nodes.pop()}
        while True:
            extra = {i for i in nodes if any(abs(GRAM[i][j]) == 1 for j in connected)}
            if not extra:
                break
            nodes -= extra
            connected |= extra
        r = COORDS[list(connected), :].rank()
        n = len(connected)
        if n == r*(r+1)//2:
            letter = 'A'
        elif n == r*(r-1):
            letter = 'D'
        else:
            assert (r, n) in ((6, 36), (7, 63))
            letter = 'E'
        types.append(letter+str(r))
    return tuple(sorted(types, reverse=True))


def blocks(subsystem):
    parts = [{i} for i in range(8)]
    for k in subsystem:
        if k < 28:
            i, j = PAIRS[k]
            parts[i].add(j)
            parts[j].add(i)
    assert all(parts[i] == parts[j] for i in range(8) for j in parts[i])
    return tuple(tuple(sorted(a)) for i, a in enumerate(parts) if i == min(a))


def systems(subsystem):
    for perm in [list(range(63))] + REFLECT[28:]:
        parts = blocks(act(subsystem, perm))
        yield perm, parts, tuple(sorted(map(len, parts), reverse=True))


def balanced(subsystem, multiplicity):
    # Every other choice of half a block differs by a sum of roots in the
    # current difference subsystem. Each chosen reflection is involutive.
    chosen = []
    for perm, parts, sizes in systems(subsystem):
        if min(sizes) == max(sizes) == multiplicity:
            half = {j for part in parts for j in part[:multiplicity//2]}
            vector = signless(2*int(i in half)-1 for i in range(8))
            chosen.append(perm[NUMBER[vector]])
    return chosen


def obstruction(subsystem, multiplicity):
    """Count saturated choices and distinct cosets in the root lattice."""
    indices = sorted(subsystem)
    mat = COORDS[indices, :].T
    h = hermite_normal_form(mat)
    smith = smith_normal_form(mat).diagonal()
    torsion = tuple(abs(int(i)) for i in smith if abs(i) > 1)
    chosen = balanced(subsystem, multiplicity)
    outside = []
    for i in chosen:
        v = COORDS[i, :].T
        assert hermite_normal_form(h.row_join(2*v)) == h
        if hermite_normal_form(h.row_join(v)) != h:
            outside.append(v)
    if outside:
        assert all(hermite_normal_form(h.row_join(v-outside[0])) == h for v in outside)
    return len(chosen), len(outside), torsion


def expected(label):
    if 'E7' in label:
        return 8
    if 'E6' in label:
        return 6
    if set(label) & {'A6', 'A7', 'D5', 'D6'}:
        return 4
    if set(label) & {'A4', 'A5'}:
        return 3
    if set(label) & {'A2', 'A3', 'D4'}:
        return 2
    return 1


def classify():
    count, reps = subsystems()
    assert (count, len(reps)) == (107911, 47)
    histogram = Counter()
    tests = {}
    for family in reps:
        label = type_of(family)
        best = min(sizes for _, _, sizes in systems(family))
        m = best[0]
        assert m == expected(label)
        histogram[m] += 1
        if min(best) == m and m in (2, 4):
            k, nonzero, torsion = obstruction(family, m)
            if 'D4' in label or 'D6' in label:
                assert not nonzero and k == (12 if 'D4' in label else 20)
            else:
                assert label.count('A3') == 2 or label == ('A7',)
                assert nonzero == k == (35 if label == ('A7',) else 18)
                assert torsion == ((4,) if len(label) == 3 else (2,))
            tests[''.join(label)] = (m, k, nonzero, torsion)
    return dict(sorted(histogram.items())), tests


if __name__ == "__main__":
    histogram, tests = classify()
    print("Closed sets, orbits:", subsystems()[0], sum(histogram.values()))
    print("Minimum largest size:", histogram)
    for k, row in sorted(tests.items()):
        print(k, row)
