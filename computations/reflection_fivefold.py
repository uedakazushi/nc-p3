"""Incidence of points and isotropic lines on the smooth quadric cut."""

from itertools import product, combinations


def normalized(v, p):
    inv = pow(next(x for x in v if x % p), -1, p)
    return tuple(x*inv % p for x in v)


def points(p):
    return sorted({normalized(v, p) for v in product(range(p), repeat=4) if any(v)})


def plane(a, b, p):
    vectors = [normalized([x+t*y for x, y in zip(a, b)], p) for t in range(p)]
    return frozenset([*vectors, b])


def symplectic(a, b, p):
    return (a[0]*b[1] - a[1]*b[0] + a[2]*b[3] - a[3]*b[2]) % p


def incidence(p):
    pts = points(p)
    lines = {plane(a, b, p) for a, b in combinations(pts, 2)}
    isotropic = set()
    for line in lines:
        a, b, *_ = line
        if symplectic(a, b, p) == 0:
            isotropic.add(line)
    flags = {v: {line for line in lines if v in line} for v in pts}
    return flags, isotropic


def verify(p):
    flags, cut = incidence(p)
    for v in flags:
        if len(flags[v]) != p*p+p+1 or len(flags[v] & cut) != p+1:
            raise ArithmeticError('fiber size')
    for v, w in combinations(flags, 2):
        common = flags[v] & flags[w]
        if len(common) != 1 or bool(common & cut) != (symplectic(v, w, p) == 0):
            raise ArithmeticError('incorrect polarity')
    return len(flags), len(set.union(*flags.values())), len(cut)


def intersections(d, n):
    """H^i L^(n-i) for n=5 and its hyperplane section n=4."""
    return [0, 2*d*d, 2*d, 1] + [0]*(n-3)


if __name__ == '__main__':
    for prime in [3, 5]:
        print(prime, verify(prime))
    print(intersections(2, 5), intersections(2, 4))
