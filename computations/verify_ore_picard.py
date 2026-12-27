"""Point counts for the elliptic K3 in sections/ore_picard.tex.

Each field element is encoded by its base-five digits, in increasing
powers of the chosen root. The counts concern the fibrewise cubic
before resolving its singular points.
"""
from collections import Counter
from itertools import product

import sympy as sp


# Coefficients in ascending order, excluding the leading 1.
MODULI = ((0,), (1, 1), (1, 0, 1))


def field_tables(modulus):
    degree = len(modulus)
    elements = range(5**degree)
    digits = [[(a // 5**i) % 5 for i in range(degree)] for a in elements]

    def encode(values):
        return sum((x % 5) * 5**i for i, x in enumerate(values))

    def plus(a, b):
        return encode(x + y for x, y in zip(digits[a], digits[b]))

    def times(a, b):
        coeff = [0] * (2 * degree - 1)
        for i, j in product(range(degree), repeat=2):
            coeff[i + j] += digits[a][i] * digits[b][j]
        for i in range(2 * degree - 2, degree - 1, -1):
            for j, c in enumerate(modulus):
                coeff[i - degree + j] -= c * coeff[i]
        return encode(coeff[:degree])

    add = [[plus(a, b) for b in elements] for a in elements]
    mul = [[times(a, b) for b in elements] for a in elements]
    assert all(len(set(row)) == len(elements) for row in mul[1:])
    return add, mul


def count(modulus):
    add, mul = field_tables(modulus)
    elements = range(len(add))
    squares = {mul[t][t] for t in elements}
    chi = [0 if t == 0 else (1 if t in squares else -1) for t in elements]
    signs = Counter()
    roots = [0, 0, 0]
    for t in elements:
        u = add[1][add[t][mul[t][t]]]
        v = add[2][add[t][mul[3][mul[t][t]]]]
        for i, value in enumerate((u, v, add[u][v])):
            roots[i] += int(value == 0)
        first = mul[t][u]
        second = mul[4][mul[t][v]]
        for x in elements:
            signs[chi[x] * chi[add[x][first]] * chi[add[x][second]]] += 1
    return (signs[-1], signs[0], signs[1]), tuple(roots)


def certificate():
    x = sp.Symbol("x")
    u = 1 + x + x**2
    v = 2 + x + 3 * x**2
    sextic = sp.Poly(u * v * (u + v), x, modulus=5)
    assert sextic.degree() == 6 and sextic.nth(0) != 0 and sextic.is_sqf
    data = [count(modulus) for modulus in MODULI]
    a, b, c = [s[2] - s[0] for s, _ in data]
    e2, r2 = divmod(a**2 - b, 2)
    e3, r3 = divmod(a**3 - 3 * a * b + 2 * c, 6)
    assert r2 == r3 == 0 and e3 != 0 and a % 5 != 0
    coeff = [1, -a, e2, -e3, 25 * e2, -625 * a, 5**6]
    poly = sp.Poly.from_list(coeff, x, modulus=3)
    for r in (1, 2, 3):
        test = sp.Poly(x ** (3**r) - x, x, modulus=3)
        assert poly.gcd(test).degree() == 0
    return data, (a, b, c), coeff


if __name__ == "__main__":
    print(certificate())
