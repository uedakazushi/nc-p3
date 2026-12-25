"""Inertia and intermediate double covers for rank-two reflection pencils."""

from collections import Counter
from itertools import product


def involutions(items):
    if not items:
        yield {}
        return
    i = items[0]
    for j in items:
        rest = tuple(k for k in items if k not in (i, j))
        for a in involutions(rest):
            yield {i: j, j: i, **a}


def incidence(p):
    # Composite cover in V_4 x V_4. Two equal inertia generators per pair.
    inertia = [0] * len(p)
    pairs = []
    for j, b in enumerate(((0, 1), (2, 3))):
        pairs.append(frozenset(b))
        for i in b:
            inertia[i] |= 1 << j
            inertia[p[i]] |= 4 << j
    group = {0}
    for v in inertia:
        group |= {u ^ v for u in group}
    degree = len(group)
    ramification = sum(degree // 2 for v in inertia if v)
    genus = 1 - degree + ramification // 2
    image = [frozenset(p[i] for i in b) for b in pairs]
    k = len(set(range(4)).intersection(p[i] for i in range(4)))
    overlap = sum(b in pairs for b in image)
    return (k, overlap), (degree // 4, 16 // degree, genus)


def profiles():
    return Counter(incidence(p) for p in involutions(tuple(range(8))))


def centralizer(p):
    """Normalized PGL_2 matrices commuting projectively with -z and 1/z."""
    out = set()
    for a, b, c, d in product(range(p), repeat=4):
        if not (a*d-b*c) % p or (a or b) != 1:
            continue
        m = (a, b, c, d)

        def equivalent(t):
            return any(all((x-s*y) % p == 0 for x, y in zip(t, m))
                       for s in (-1, 1))

        if equivalent((a, -b, -c, d)) and equivalent((d, c, b, a)):
            out.add(m)
    return out


if __name__ == "__main__":
    for key, value in sorted(profiles().items()):
        print(key, value)
    print(sorted(centralizer(13)))
