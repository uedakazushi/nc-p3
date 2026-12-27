"""Two ends of the period-one path in the marked 2-torsion component Q_{4,2} over Q(i)."""
from itertools import combinations, permutations, product

import sympy as sp

from verify_negative_component_quotient import K, coefficients


def axes():
    a, b = sp.symbols("a b")
    w = coefficients(sp.Matrix([[a, b], [b, -a]]), -1)
    for word, value in w.items():
        for j, shift, signs in [(0, 1, (1, 1, -1, 1)), (1, 0, (1, -1, 1, 1))]:
            other = list(word)
            other[j], other[j + 2] = word[j + 2] ^ shift, word[j] ^ shift
            assert sp.cancel(value * signs[other[j]] - w[tuple(other)] * signs[word[j]]) == 0

    block = sp.Matrix(4, 4, lambda j, l:
                      w[j, l, j ^ 1, l ^ 1] * (1, 1, -1, 1)[j] * (-1, 1, 1, 1)[l])
    c = 2*a/(a*a+b*b)
    target = sp.Matrix([[-b, 1], [b, 1], [1, c], [-1, c]])
    assert (block - target[:, [0, 0, 1, 1]]).applyfunc(sp.cancel).is_zero_matrix


def special_fiber():
    t = sp.Symbol("t")
    h = t**4
    w = coefficients(sp.Matrix([[h, 1], [h**2, -h]]), -h**2)
    weights = [(1, 1, 4, 0), (-1, -5, 0, 0), (1, 1, 4, 0), (-5, -1, 0, 0)]
    for j, shift in enumerate([2, 2, 3, 3]):
        orders = {weights[(j+1) % 4][x ^ shift] - weights[j][x] + 4*(x >= 2)
                  for x in K}
        assert orders == {(-1, 5, -1, 5)[j]}
    special = {}
    for word, value in w.items():
        exponent = sum(row[x] for row, x in zip(weights, word))
        poly = sp.Poly(sp.cancel(value * t**exponent), t, domain=sp.QQ)
        if poly.nth(0):
            special[word] = poly.nth(0)
    assert len(special) == 32
    return special


def quantum():
    i = sp.I
    r = sp.Matrix([[1, i], [1, -i]])
    h = sp.Matrix([[1, 1], [1, -1]])
    p = sp.eye(4)[:, [3, 2, 0, 1]]
    u = sp.diag(r, h)
    v = p * sp.diag(h, r)
    changes = (u, v, u, v.conjugate())
    w = {}
    for word, value in special_fiber().items():
        for out in product(K, repeat=4):
            factor = sp.prod(g[y, x] for g, y, x in zip(changes, out, word))
            w[out] = w.get(out, 0) + factor * value
    w = {k: sp.expand(v) for k, v in w.items() if sp.expand(v)}
    assert set(w) == set(permutations(K))
    for j in K:
        q = {}
        for x, y in combinations(K, 2):
            ratios = set()
            for k in w:
                if (k[j], k[(j+1) % 4]) == (x, y):
                    other = list(k)
                    other[j], other[(j+1) % 4] = y, x
                    ratios.add(sp.cancel(-w[tuple(other)] / w[k]))
            assert len(ratios) == 1
            q[x, y] = ratios.pop()
        assert [sp.cancel(q[x, y]*q[y, z]/q[x, z])
                for x, y, z in combinations(K, 3)] == [i, -i, i, -i]


if __name__ == "__main__":
    axes()
    quantum()
    print("PASS: two axes, regular coefficients, 32 to 24 terms and four triangle tables.")
