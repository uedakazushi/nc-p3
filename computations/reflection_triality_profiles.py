"""Two cubic quotients of a triality cover of the line.

The 24 roots, 12 axes and 3 frames are the short ones. Each of the three
long frames is labelled by a partition of the initial four axes. Rows are
numbered from zero, as in the text. All counts use integer arithmetic.
"""
from collections import Counter, defaultdict
from itertools import product

from reflection_pencil_groups import (
    conjugate, cycle, cycle_type, generated, inverse, multiply, profiles)
from reflection_triality import (
    IDENTITY, SHORT, WEYL, area, index, line_action, order)


def short_frames(p):
    return bytes(p[i]//8 for i in (0, 8, 16))


def long_frames(p):
    def frame(i):
        coords = tuple(x+y for x, y in zip(SHORT[p[0]], SHORT[p[i]]))
        a, b = (j for j in range(4) if coords[j])
        return b-1 if a == 0 else 5-a-b
    return bytes(frame(i) for i in (1, 2, 3))


def defects(p):
    m = order(p)
    q, trace = IDENTITY, 0
    for _ in range(m):
        trace += sum(SHORT[q[i]][i] for i in range(4))
        q = multiply(p, q)
    assert trace % (2*m) == 0
    return (m, index(short_frames(p)), index(line_action(p)), index(p),
            4-trace//(2*m))


def rows():
    parts = defaultdict(list)
    for p in sorted(WEYL - {IDENTITY}):
        parts[defects(p)].append(p)
    return [parts[k] for k in sorted(parts)]


def lifts(p):
    """Local degrees over each point of the first cubic.

    Each entry gives the cubic index and the cycles on 4 and 8 letters.
    """
    out = []
    h = short_frames(p)
    for i in range(3):
        orb = cycle(h, i)
        if i != min(orb):
            continue
        t = IDENTITY
        for _ in orb:
            t = multiply(p, t)
        def restrict(x, n):
            return cycle_type(bytes(j-n*i for j in x[i*n:(i+1)*n]))
        out.append((len(orb), restrict(line_action(t), 4), restrict(t, 8)))
    return tuple(sorted(out))


def candidates(parts):
    nums = [defects(v[0]) for v in parts]
    signs = [(a % 2, index(long_frames(v[0])) % 2)
             for (_, a, *_), v in zip(nums, parts)]
    for v, (_, bit) in zip(parts, signs):
        assert all(index(long_frames(g)) % 2 == bit for g in v)
    for r in profiles(nums, (4, 22, 48, 10)):
        if area(tuple(nums[i][0] for i in r)) <= 0:
            continue
        image = {signs[i] for i in r} - {(0, 0)}
        yield r, len(image) >= 2


def counts(parts, r):
    """Count product-one tuples, grouping by the order of their image."""
    first, *middle, last = (parts[i] for i in r)
    seen, end = set(), set(last)
    tally = Counter()
    for x in first:
        if x in seen:
            continue
        orbit = {conjugate(p, x) for p in WEYL}
        assert orbit <= set(first)
        seen.update(orbit)
        for tail in product(*middle):
            a = x
            for y in tail:
                a = multiply(a, y)
            if inverse(a) in end:
                tally[len(generated((x,)+tail))] += len(orbit)
    return tally


if __name__ == '__main__':
    parts = rows()
    for i, part in enumerate(parts):
        print(i, defects(part[0]), index(long_frames(part[0])) % 2, len(part))
    for r, ok in candidates(parts):
        print('Profile:', r, dict(counts(parts, r)) if ok else 'dependent')
    for i in (1, 4, 5, 9, 12, 13):
        local = {lifts(g) for g in parts[i]}
        assert len(local) == 1
        print('Local:', i, local.pop())
