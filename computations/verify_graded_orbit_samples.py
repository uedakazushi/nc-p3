"""All proper spans and positive chambers of S_(3,1)(k^4) det^(-1).

The last coordinate of every weight is determined by its first three.
The unipotent check is ordinary linear algebra over the rationals.
"""
from itertools import combinations, product
from math import gcd
from sympy import Matrix, zeros


def monomials(n):
    return [a for a in product(range(n+1), repeat=4) if sum(a) == n]


def cross(x, y):
    return tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def primitive(v):
    g = gcd(*v)
    return tuple((x//g if next(t for t in v if t) > 0 else -x//g) for x in v)


def torus():
    mult = {tuple(i-1 for i in a[:3]): sum(i > 0 for i in a)-1
            for a in monomials(4) if max(a) != 4}
    assert sum(mult.values()) == 45
    assert mult.pop((0, 0, 0)) == 3
    planes = {primitive(n) for v, w in combinations(mult, 2) if any(n := cross(v, w))}
    assert Matrix(list(mult)).rank() == 3
    bounds = {1: 0, 2: 0}
    for n in planes:
        weights = [v for v in mult if not dot(n, v)]
        # On the boundary perpendicular to v, perturb to either side.
        # The leading and perturbation signs give every open chamber.
        for v in weights:
            u = cross(n, v)
            for first, second in product((1, -1), repeat=2):
                pos = [w for w in weights if (first*dot(u, w), second*dot(v, w)) > (0, 0)]
                rank = 2 if any(any(cross(pos[0], w)) for w in pos) else 1
                bounds[rank] = max(bounds[rank], sum(mult[w] for w in pos))
    # Also count all positive supports of rank one, including those not
    # equal to the full positive half of a plane.
    bounds[1] = max(sum(mult[w] for w in mult if not any(cross(v, w)) and dot(v, w) > 0)
                    for v in mult)
    assert bounds == {1: 2, 2: 8}
    print(len(planes), 'planes, maximal positive dimensions by rank:', bounds)


def unipotent():
    basis = [(i, a) for i in range(4) for a in monomials(3)]
    quartics = monomials(4)
    def add(a, i, j=None):
        return tuple(x+(i == k)-(j == k) for k, x in enumerate(a))

    matrix = zeros(len(quartics), len(basis))
    for col, (i, a) in enumerate(basis):
        matrix[quartics.index(add(a, i)), col] = 1
    assert len(basis)-matrix.rank() == 45
    for i, j in ((0, 2), (0, 3), (1, 3)):
        act = zeros(len(basis))
        for col, (k, a) in enumerate(basis):
            if j == k:
                act[basis.index((i, a)), col] += 1
            if a[j]:
                act[basis.index((k, add(a, i, j))), col] += a[j]
        matrix = matrix.col_join(act)
    assert len(basis)-matrix.rank() == 6
    print('radial condition and three infinitesimal actions: dimension 6')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('assertions must be enabled')
    torus()
    unipotent()
