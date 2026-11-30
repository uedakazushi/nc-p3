"""Check the graph and mark obstruction on clustered sextic plane nets."""

from itertools import combinations
from math import comb
from random import Random

from sympy import Matrix

from verify_sectional_seventeen_five_centre_quadric_chart import PRIME, certificate, row_basis


def powers(d):
    return [(i, j) for i in range(d+1) for j in range(d+1-i)]


def jets(mons, point, a, b):
    x, y = point
    return [comb(i, a)*comb(j, b)*x**(i-a)*y**(j-b) if i >= a and j >= b else 0
            for i, j in mons]


def curve_jets(mons, point, slopes, length):
    """Coefficients along x=x0+t, y=y0+sum(slopes[i]*t**(i+1))."""
    from sympy import Poly, symbols
    t = symbols("t")
    x, y = point
    arc = y + sum(c*t**(i+1) for i, c in enumerate(slopes))
    cols = [Poly((x+t)**i*arc**j, t) for i, j in mons]
    return [[poly.nth(j) for poly in cols] for j in range(length)]


def basis(rows):
    result = []
    for v in Matrix(rows).nullspace():
        result.append([int(a.p)*pow(int(a.q) % PRIME, -1, PRIME) % PRIME for a in v])
    return result


def evaluation(vectors, mons, x, y):
    vals = [pow(x, i, PRIME)*pow(y, j, PRIME) % PRIME for i, j in mons]
    return [sum(a*b for a, b in zip(v, vals)) % PRIME for v in vectors]


def profile(k, above_p, other):
    sites = [(0, 0), (2, 0), (1, 1), (3, 9), (4, 16)]
    o = (5, 7 if k == 0 else 25)
    six = sites+[o]
    for triple in combinations(six, 3):
        assert Matrix([[1, x, y] for x, y in triple]).det() % PRIME
    assert len(row_basis([jets(powers(2), p, 0, 0) for p in six])) == 6
    cubics, sextics = powers(3), powers(6)
    kernel = basis([jets(cubics, p, 0, 0) for p in six])
    rows = [jets(sextics, p, a, b) for p in sites for a, b in ((0, 0), (1, 0), (0, 1))]
    rows += [jets(sextics, sites[0], a, b) for a, b in ((2, 0), (3, 0), (1, 1))]
    slopes = [10 if k == 2 else 2, 3, 4]
    rows += curve_jets(sextics, o, slopes, k+2)
    assert k+above_p+sum(other) == 2
    if above_p:
        rows += curve_jets(sextics, sites[0], [0, 1], 4+above_p)[4:]
    for t, multiplicity in enumerate(other, 6):
        rows += curve_jets(sextics, (t, t*t), [2*t, 1], multiplicity)
    full = basis(rows)
    assert len(kernel) == 4 and len(full) == 6
    rng = Random(1145)
    projection = [[rng.randrange(-9, 10) for _ in range(6)] for _ in range(4)]
    source = [(rng.randrange(PRIME), rng.randrange(PRIME)) for _ in range(55)]
    probes = [[rng.randrange(PRIME) for _ in range(4)] for _ in range(55)]
    samples = []
    for x, y in source:
        h = evaluation(full, sextics, x, y)
        image = [sum(c*t for c, t in zip(row, h)) % PRIME for row in projection]
        samples.append((image, evaluation(kernel, cubics, x, y)))
    return certificate(samples, probes)


if __name__ == "__main__":
    profiles = [(0, 0, (1, 1)), (0, 0, (2,)), (0, 1, (1,)), (0, 2, ()),
                (1, 0, (1,)), (1, 1, ()), (2, 0, ())]
    for k, above_p, other in profiles:
        assert profile(k, above_p, other) == 19
    print("Verified all seven cluster strata: graph rank 99 and quartic minor rank 19 in each")
