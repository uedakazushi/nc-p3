"""Reconstruct the elliptic four-branch data and check the moving cross ratio."""
from itertools import product

from septic_two_halves import affine, bracket, ratio
from septic_two_torelli import P, TORSION, add, neg, on_curve, slope, twice


def reconstruct(triple):
    u, v, w = triple
    branch = [None, neg(add(v, w)), neg(add(u, w)), neg(add(u, v))]
    bundle = neg(add(u, add(v, w)))
    if len(set(branch)) != 4:
        raise ValueError("the three images in the inversion quotient must be distinct")
    return branch, bundle


def retrieve(branch, bundle):
    return [add(add(branch[0], c), neg(bundle)) for c in branch[1:]]


def projection(c, e):
    """The complete system with divisor [0]+[e]."""
    if c is None or c == e:
        return 1, 0
    x, y = c
    if e is None:
        return x, 1
    if x == e[0]:
        return slope(c), 1
    return y+e[1], x-e[0]


def normalize(triple, c):
    """Send the images in E/{+1,-1} to 1,0,infinity respectively."""
    u, v, w = (projection(z, None) for z in triple)
    t = projection(c, None)
    return affine((bracket(t, v)*bracket(u, w), bracket(t, w)*bracket(u, v)), P)


def check(triple, eta):
    r, bundle = reconstruct(triple)
    assert retrieve(r, bundle) == list(triple)
    assert twice(bundle) == add(add(r[0], r[1]), add(r[2], r[3]))
    value = ratio([projection(z, add(bundle, eta)) for z in r], P)
    assert value == normalize(triple, eta)
    return value


def sample_triples():
    for has_center in (False, True):
        for overlap in range(4-int(has_center)):
            triple = ([None] if has_center else []) + TORSION[1:1+overlap]
            triple += [(1, 45), (2, 74), (8, 45)][:3-len(triple)]
            yield has_center, overlap, triple


def checks():
    points = [None]+[q for q in product(range(P), repeat=2) if on_curve(q)]
    counts = {}
    for has_center, overlap, triple in sample_triples():
        for z in points:
            check(triple, z)
        values = [check(triple, t) for t in TORSION]
        assert len(set(values)) == 4
        assert len({0, 1, None}.intersection(values[1:])) == overlap
        assert (values[0] in {0, 1, None}) == has_center
        counts[has_center, overlap] = len(points)
    return counts


if __name__ == "__main__":
    print("moving ratios by center and overlap", checks())
