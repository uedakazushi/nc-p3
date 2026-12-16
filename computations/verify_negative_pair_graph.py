#!/usr/bin/env python3
"""Negative two-pair charts including primitive fourth-root face values.

Everything below is an identity in a Laurent polynomial ring over Q after
inverting only a and a+1/a. No division by a deformation coefficient.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations

import sympy as sp

a, A, B, C, D, x, y, w, r = sp.symbols("a A B C D x y w r")
h, k = a-1/a, a+1/a
u, v, s, t = D*B/(2*a), D*C/a, -a*D*A, -D*B/(2*a)
rules = {
    'yx': {'xy': 1, 'zz': D},
    'zx': {'xz': a},
    'zy': {'yz': 1/a},
    'wx': {'xw': 1/a, 'xz': u, 'yz': v},
    'wy': {'yw': a, 'xz': s, 'yz': t},
    'wz': {'zw': -1, 'xx': A, 'xy': B, 'yy': C},
}


@lru_cache(None)
def normal(word, last=False):
    descents = [j for j in range(len(word)-1) if word[j:j+2] in rules]
    if not descents:
        return {word: sp.Integer(1)}
    j = descents[-1 if last else 0]
    result = defaultdict(lambda: 0)
    for pair, c in rules[word[j:j+2]].items():
        for m, d in normal(word[:j]+pair+word[j+2:], last).items():
            result[m] += c*d
    return {m: sp.cancel(c) for m, c in result.items() if sp.cancel(c) != 0}


def edge(left, right):
    return {p: sp.expand(left[p[0]]*right[p[1]]
                         - sum(c*left[b[0]]*right[b[1]] for b, c in row.items()))
            for p, row in rules.items()}


def verify():
    for triple in combinations('wzyx', 3):
        word = ''.join(triple)
        assert normal(word) == normal(word, True)

    # Chart z=z'=1. Impose the two mixed z-relations and then wz.
    H = a*A*x**2 + B*x*y/a + C*y**2/a
    G = A*x**2 + (1+a**-2)*B*x*y/2 + C*y**2
    rows = edge(dict(x=x, y=y, z=1, w=w), dict(x=a*x, y=y/a, z=1, w=H-w))
    assert sp.cancel(rows.pop('yx') - (h*x*y-D)) == 0
    for pair, coefficient in [('wx', x), ('wy', y)]:
        assert sp.cancel(rows.pop(pair).subs(D, h*x*y) - coefficient*(k*w-G)) == 0
    assert all(sp.cancel(value) == 0 for value in rows.values())

    # Boundary z=z'=0, with the first pair proportional with ratio 1.
    rows = edge(dict(x=x, y=y, z=0, w=w), dict(x=x, y=y, z=0, w=r))
    for pair, value in [('wz', -A*x**2-B*x*y-C*y**2),
                        ('wx', x*(w-r/a)), ('wy', y*(w-a*r))]:
        assert sp.cancel(rows.pop(pair)-value) == 0
    assert all(sp.cancel(value) == 0 for value in rows.values())

    # The six edge differentials at the constant coordinate point w.
    X, Y, Z, z = sp.symbols('X Y Z z')
    rows = edge(dict(x=x, y=y, z=z, w=1), dict(x=X, y=Y, z=Z, w=1))
    variables = [x, y, z, X, Y, Z]
    linear = sp.Matrix(list(rows.values())).jacobian(variables).subs(dict.fromkeys(variables, 0))
    assert linear[:3, :] == sp.zeros(3, 6) and linear[3:, 3:] == sp.eye(3)


if __name__ == '__main__':
    verify()
    print("PASS: four overlaps, both point charts, spatial tangent at w")
