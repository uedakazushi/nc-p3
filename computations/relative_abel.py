"""Relative canonical interpolation in a trivialized P^4-bundle."""
from itertools import combinations, combinations_with_replacement

from flint import fmpz_mat


def quartic(t):
    return [t**i for i in range(5)]


def quadrics(point):
    return [point[i] * point[j] for i, j in combinations_with_replacement(range(5), 2)]


def kernels(first, second):
    sets = [[quartic(t) for t in sample] for sample in (first, second)]
    for points in sets:
        assert len(points) == 6
        assert all(fmpz_mat(list(b)).rank() == 5 for b in combinations(points, 5))
        for p in points:
            assert all(p[i] * p[j+1] == p[i+1] * p[j] for i, j in combinations(range(4), 2))
    return tuple(15 - fmpz_mat([quadrics(p) for p in data]).rank()
                 for data in [*sets, sets[0]+sets[1]])


def degrees():
    # Bidegrees on the product obtained by base change by multiplication by two.
    h, c, ks = (8, 2), (16, 6), (0, -2)

    def pairing(a, b):
        return a[0] * b[1] + a[1] * b[0]

    assert tuple(2*a for a in h) == tuple(a+b for a, b in zip(c, ks))
    return pairing(h, h)//4, pairing(c, c)//4, pairing(h, c)//4, c[1]


if __name__ == "__main__":
    print("quadrics on six, six, union", kernels(range(6), range(6, 12)))
    print("H^2, D^2, H.D, cover", degrees())
