"""Root residues, lines and Weyl orbits for smooth Reye congruences.

The finite parts of the proof use an unordered basis with prescribed sum
modulo its central transvection.  The root subgroup is computed by
reflections, without traversing the ambient orthogonal group.
"""

from collections import Counter
from functools import lru_cache
from itertools import combinations

from reflection_reye_frames import (
    U, dual, forbidden, frames, lines, pair, q, reflect, word)


def models():
    """Simple roots in the ten-bit model.  A7+ has a one-dimensional kernel."""
    a = [3 << i for i in range(7)]
    h = U ^ 7
    for n in range(1, 8):
        yield 'A'+str(n), a[:n]
    yield 'A7+', a[:6]+[a[0] ^ a[2] ^ a[4]]
    for n in range(4, 8):
        yield 'D'+str(n), a[1:n]+[h]
    yield 'E6', a[:5]+[h]


def span(rows):
    result = {0}
    for v in rows:
        result |= {v ^ w for w in result}
    return result


def root_system(name, simple):
    """Normalize one root to U and close the simple roots under reflections."""
    s = simple[0]
    z = next(a for a in range(U) if q(a) and pair(a, s) and pair(a, U))
    basis = [reflect(z ^ U, reflect(z ^ s, a)) for a in simple]
    n = len(basis)
    assert basis[0] == U and all(q(a) for a in basis)
    edges = {(i, j) for i, j in combinations(range(n), 2)
             if pair(basis[i], basis[j])}
    if name[0] == 'A':
        assert edges == {(i, i+1) for i in range(n-1)}
    else:
        fork = 1 if name[0] == 'D' else 2
        assert edges == {(i, i+1) for i in range(n-2)} | {(fork, n-1)}
    assert len(span(basis)) == 1 << (n - (name == 'A7+'))
    delta = set(basis)
    while True:
        extra = {a ^ b for a, b in combinations(delta, 2) if pair(a, b)} - delta
        if not extra:
            break
        delta |= extra
    assert all(q(v) for v in delta)
    assert len(delta) == {'A': n*(n+1)//2, 'D': n*(n-1), 'E': 36}[name[0]]
    return frozenset(delta)


def incidence_key(triples):
    """Maximal sorted list of columns of the incidence matrix over row orders.

    At each step, smaller sorted prefixes cannot win, even after appending
    further bits.  A tuple also records unused points by zero columns.
    """
    def extend(values, rows):
        if not rows:
            return tuple(sorted(values))
        best, ties = [], []
        for t in rows:
            column = [2*v+((t >> i) & 1) for i, v in enumerate(values)]
            prefix = sorted(column)
            if prefix > best:
                best, ties = prefix, []
            if prefix == best:
                ties.append((column, t))
        return max(extend(column, rows-{t}) for column, t in ties)
    return extend([0]*10, set(triples))


def degrees(triples):
    """Sorted vertex degrees for the graph where disjoint triples meet."""
    return tuple(sorted(sum(not a & b for a in triples) for b in triples))


@lru_cache(maxsize=1)
def candidates():
    return {f: forbidden(f) for f in frames()}


def orbits(delta):
    """All admissible frames modulo the stabilizer of the root line."""
    todo = {f for f, bad in candidates().items() if not bad & delta}
    generators = sorted(v for v in delta if v != U and not pair(v, U))
    tables = [[reflect(v, i) for i in range(1024)] for v in generators]
    seen = set()
    while todo:
        f = todo.pop()
        orbit = [f]
        seen.add(f)
        for t in orbit:
            for g in tables:
                b = tuple(sorted(map(g.__getitem__, t)))
                b = min(b, dual(b))
                if b in todo:
                    todo.remove(b)
                    seen.add(b)
                    orbit.append(b)
                else:
                    assert b in seen
        yield f, len(orbit)


def profiles(delta):
    kinds, counts = {}, Counter()
    expected = sum(pair(v, U) for v in delta)//2
    for f, size in orbits(delta):
        triples = lines(f, delta)
        assert len(triples) == expected
        assert all((a & b).bit_count() <= 1 for a, b in combinations(triples, 2))
        graph = degrees(triples)
        code = incidence_key(triples)
        if graph in kinds:
            assert kinds[graph] == code
        else:
            kinds[graph] = code
        counts[graph, size] += 1
    return kinds, counts


def analyze():
    for name, simple in models():
        delta = root_system(name, simple)
        kinds, counts = profiles(delta)
        yield name, delta, kinds, counts


def display(name, delta, kinds, counts):
    good = sum(size*count for (_, size), count in counts.items())
    print(name, len(delta), good, sum(counts.values()))
    for (graph, size), n in sorted(counts.items()):
        print(' ', ''.join(map(str, graph)) or '-', size, n, kinds[graph])


if __name__ == '__main__':
    for item in analyze():
        display(*item)
