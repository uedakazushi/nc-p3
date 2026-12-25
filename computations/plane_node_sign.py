"""Orientation under interchange of the two skew lines."""
from itertools import combinations
from math import prod
from plane_node_degree import fiber, WEIGHTS


def sign(u):
    return prod((x+y)/(x-y) for x, y in combinations(u, 2))


def exchanged(ring, u):
    z = ring.gen()
    f = prod(z-x for x in u)
    a, b, c = -f[4], -f[2], -f[0]
    d, e, k = f[5], f[3], f[1]
    alpha, half, gamma = a*e-b*d, a*k-c*d, b*k-c*e
    resultant = half**2-alpha*gamma
    assert resultant == -prod(x+y for x, y in combinations(u, 2))
    s = [x*x for x in u]
    return prod((alpha*x*y+half*(x+y)+gamma)/(x-y)
                for x, y in combinations(s, 2))/resultant**5


def verify():
    ring, points = fiber()
    values = {}
    for u in points:
        s = sign(u)
        assert s**2 == ring.base_field()(prod(WEIGHTS))
        assert exchanged(ring, u) == -s
        assert sign([u[1], u[0]]+u[2:]) == -s
        assert sign([1/x for x in u]) == s
        values[int(s)] = values.get(int(s), 0)+1
    return sorted(values.items())


if __name__ == "__main__":
    print("two signs and their counts", verify())
