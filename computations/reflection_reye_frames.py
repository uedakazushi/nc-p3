"""Numerical degree ten polarizations on Enriques surfaces.

Binary words are sums of the ten degree-three isotropic classes.  All
enumerations use exact integers.  A frame is unordered and represented by
its sorted ten words.  No sample period is used to infer a Picard number.
"""

from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import comb, factorial, prod

import sympy as sp

U = (1 << 10) - 1
STANDARD = tuple(1 << i for i in range(10))


def q(a):
    return (a.bit_count() >> 1) & 1


def pair(a, b):
    return ((a & b).bit_count() ^ (a.bit_count() & b.bit_count())) & 1


def reflect(a, b):
    """Return the image of b under the transvection with center a."""
    return b ^ (a if pair(a, b) else 0)


def word(xs):
    return sum(1 << i for i in xs)


def verify_lifts():
    """Check every anisotropic residue against its integral lift."""
    counts = Counter()
    for v in range(1 << 10):
        if not q(v):
            continue
        k = v.bit_count()
        support = [i for i in range(10) if v & (1 << i)]
        if k == 2:
            a, b = 0, [0]*10
            b[support[0]], b[support[1]] = -1, 1
        elif k == 3:
            a, b = 3, [1-int(i in support) for i in range(10)]
            b[support[0]] = 2
        elif k == 6:
            a, b = 2, [int(i in support) for i in range(10)]
        elif k == 7:
            a, b = 1, [1-int(i in support) for i in range(10)]
        else:
            assert k == 10
            a, b = 4, [3]+[1]*9
        assert 3*a == sum(b) and a*a - sum(t*t for t in b) == -2
        assert all(pair(v, e) == (t & 1) for e, t in zip(STANDARD, b))
        counts[k] += 1
    return counts


def bounds():
    """Possible (pushforward square, ample degree, difference) before exclusions."""
    candidates = [set() for _ in range(3)]
    # (T^2, HT) for the three small-degree situations.  The inequalities
    # in the proof bound y by 2 and m by 6, including the pair (1,4).
    for i, (t, h) in enumerate([(-2, 0), (-2, 1), (0, 2)]):
        for y in range(-4, 3, 2):
            for m in range(1, 7):
                if 10*y > m*m or (y == 0 and m < 3):
                    continue
                for d in range(-4, 5):
                    if (d*d > 2*y-4*t or (m+d) % 2 or m+d > 2*h
                            or (i == 1 and (m, d) != (5, -3))):
                        continue
                    candidates[i].add((y, m, d))
    n = sp.Symbol('n')
    polynomial = sum((-1)**j * comb(4, j)
                     * sp.expand_func(sp.binomial(n+3-j, 3))**2 for j in range(5))
    assert sp.expand(polynomial-10*n*n-2) == 0
    return list(map(sorted, candidates))


def transform(frame, a):
    return tuple(sorted(reflect(a, v) for v in frame))


def dual(frame):
    """Apply the central involution when the sum is U."""
    return tuple(U ^ v for v in reversed(frame))


@lru_cache(maxsize=1)
def frames():
    """Traverse the orbit with sum U before dividing by t_U."""
    generators = [3 << i for i in range(9)] + [63, U]
    assert all(q(a) == 1 and not pair(U, a) for a in generators)
    tables = [[reflect(a, i) for i in range(1024)] for a in generators]
    seen, queue = {STANDARD}, [STANDARD]
    for frame in queue:
        for table in tables:
            image = tuple(sorted(map(table.__getitem__, frame)))
            if image not in seen:
                queue.append(image)
                seen.add(image)
    order = 2**16 * prod(2**(2*i)-1 for i in range(1, 5))
    assert len(seen) * factorial(10) == 2*order
    assert all(dual(f) in seen and f != dual(f) for f in seen)
    return tuple(f for f in queue if f < dual(f))


def forbidden(frame):
    return {a ^ b for a, b in combinations(frame, 2)}


def lines(frame, delta):
    """Index triples of the lines.  frame has sum U and must be admissible."""
    assert U in delta and not forbidden(frame) & delta
    return [word((i, j, k)) for i, j, k in combinations(range(10), 3)
            if U ^ frame[i] ^ frame[j] ^ frame[k] in delta]


def distribution():
    counts = Counter()
    for frame in frames():
        assert all(q(v) == 0 and pair(v, U) for v in frame)
        assert all(pair(v, w) for v, w in combinations(frame, 2))
        counts.update(forbidden(frame))
    assert set(counts) == {w for w in range(U) if q(w) and not pair(U, w)}
    return Counter(counts.values())


if __name__ == '__main__':
    print('Small classes', bounds())
    print('Lifts by weight', sorted(verify_lifts().items()))
    print('Classes for one residue', len(frames()))
    print('Omitted frames per additional orthogonal residue', dict(distribution()))
