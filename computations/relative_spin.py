"""Grassmannian cohomology bounds and Chern numbers of the line curve."""
from itertools import combinations

from sympy import Poly, expand, symbols

# Sym^u Q(t) tensored with Sym^v K^*
FACTORS = {"O": (0, 0, 0), "O1": (0, 1, 0), "O2": (0, 2, 0),
           "E": (2, 1, 0), "E'": (0, 1, 2)}
KOSZUL = [(2, -3), (2, -5), (0, -6)]


def degree(u, t, v):
    seq = (u + t + 3, t + 2, 1, -v)
    if len(set(seq)) < 4:
        return None
    return sum(i < j for i, j in combinations(seq, 2))


def terms(factor, koszul):
    u, t, v = factor
    w, s = koszul
    for i in range(min(u, w) + 1):
        yield u + w - 2 * i, t + s + i, v


def bounds(name):
    result = []
    for k in KOSZUL:
        values = [degree(*e) for e in terms(FACTORS[name], k)]
        result.append(min((d for d in values if d is not None), default=None))
    return result


def curve_numbers():
    x, y = symbols("x y")
    h = x + y
    roots = 2 * x + h, 2 * h, 2 * y + h
    c3 = expand(roots[0] * roots[1] * roots[2])
    assert expand(c3 - 2 * h * (3 * h**2 + 4 * x * y)) == 0

    def integrate(z):
        return Poly((x - y) * z, x, y).coeff_monomial(x**3 * y**2)

    return integrate(h * c3), 1 + integrate((sum(roots) - 4 * h) * c3) / 2


if __name__ == "__main__":
    for title in FACTORS:
        print(title, bounds(title))
    print("degree, genus", curve_numbers())
