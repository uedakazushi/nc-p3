"""Harmonic boundary and the finite translation count for the four sections."""
from itertools import combinations, permutations, product

K = range(4)


def bracket(p, q):
    return p[0]*q[1] - p[1]*q[0]


def harmonic(p, q, a, b):
    """Four distinct points in homogeneous coordinates."""
    f = bracket(p, a)*bracket(q, b)
    g = bracket(q, a)*bracket(p, b)
    if not f*g*(f-g):
        raise ValueError("distinct points required")
    assert (f*f == g*g) == (f == -g)
    return f == -g


def harmonic_sets(points):
    return {frozenset(t) for t in permutations(points, 4) if harmonic(*t)}


def orbits():
    """Two pairs per difference, six simple intersections per pair.

    A half of a pair specifies which translate of a representative we
    use.  The involution of the pair acts freely on the six points.
    """
    representatives = {}
    for pair in combinations(K, 2):
        i, j = pair
        d = i ^ j
        for half, sheet in product(pair, range(3)):
            orbit = frozenset((tuple(sorted((i ^ t, j ^ t))), half ^ t, sheet) for t in K)
            assert len(orbit) == 4
            representatives.setdefault(d, set()).add(orbit)
    return {d: len(reps) for d, reps in representatives.items()}


if __name__ == "__main__":
    points = [(i, 1) for i in (0, 1, 3, 8, 19)] + [(1, 0)]
    print("harmonic sets", len(harmonic_sets(points)))
    counts = orbits()
    print("covers by difference", counts, "categories", 2*sum(counts.values()))
