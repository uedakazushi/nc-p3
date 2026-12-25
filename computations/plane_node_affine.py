"""Invert triples of affine quadruples for the distinct one-node locus."""
from itertools import combinations, permutations
from math import gcd

S4 = list(permutations(range(4)))


def project(a):
    shifted = [v-a[0] for v in a]
    div = gcd(*shifted)
    assert div
    if next(x for x in shifted if x) < 0:
        div = -div
    return tuple(x//div for x in shifted)


def permute(a, p):
    return project([a[i] for i in p])


def orbit(a):
    return {permute(a, p) for p in S4}


def line(a, b):
    _, x, y, z = project(a)
    _, u, v, w = project(b)
    h = (y*w-z*v, z*u-x*w, x*v-y*u)
    return (-sum(h),)+h


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def allowed(a, b, c):
    rows = [project(r) for r in (a, b, c)]
    if len(set(rows)) < 3 or min(len(set(r)) for r in rows) < 4:
        return False
    h = line(a, b)
    return (all(h) and dot(h, c) == 0 and
            all(sum(i*j*k for i, j, k in zip(h, s, t))
                for s, t in combinations(rows, 2)))


def canonical(rows):
    return min(tuple(sorted(permute(r, p) for r in rows)) for p in S4)


def solutions(a, b, c):
    return {canonical((a, s, t)) for s in orbit(b) for t in orbit(c) if allowed(a, s, t)}


def mix(a, b, i, j):
    return tuple(i*x+j*y for x, y in zip(a, b))


def cases():
    a = (0, 1, 5, 19)
    b = (0, 8, 27, 39)
    alt = permute(a, (1, 2, 0, 3))
    return [(a, b, mix(a, b, 2, 3)), (a, mix(a, alt, 1, 7), mix(a, alt, 3, -8))]


if __name__ == "__main__":
    for triple in cases():
        print("affine triples", triple, "valid", allowed(*triple), "fiber", len(solutions(*triple)))
