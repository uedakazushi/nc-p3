"""Exact syzygy calculations on two integral singular genus-one models."""

from itertools import combinations_with_replacement
import sympy as sp

T, Z = sp.symbols('t z')
FRAME = [
    [1, 0, 2, -1, 0, 1, 0, -1],
    [0, 1, 0, 1, 0, -1, 1, 1],
    [1, -1, 1, 0, 2, 0, 1, 1],
    [0, 2, -1, 1, -1, 1, 1, 0],
]


def basis(n, z, mode):
    if mode == 'node':
        return [1+z*T**n] + [T**i for i in range(1, n)]
    if mode == 'cusp':
        return [1+z*T] + [T**i for i in range(2, n+1)]
    raise ValueError('node or cusp')


def coordinates(expressions, n, mode):
    rows = range(n) if mode == 'node' else [0]+list(range(2, n+1))
    expanded = [sp.Poly(p, T) for p in expressions]
    return sp.Matrix([[p.nth(i) for p in expanded] for i in rows])


def frame(mode):
    return list(sp.Matrix(FRAME)*sp.Matrix(basis(8, int(mode == 'node'), mode)))


def minors(a):
    result = []
    for j in range(a.cols):
        b = a.copy()
        b.col_del(j)
        result.append((-1)**j*b.det(method='domain-ge'))
    return sp.Matrix(result)


def primitive(a):
    g = sp.gcd_list(list(a))
    return a.applyfunc(lambda v: sp.cancel(v/g))


def syzygy(mode):
    multiplication = coordinates([u*v for u in frame(mode) for v in basis(3, Z, mode)], 11, mode)
    relation = primitive(minors(multiplication)).reshape(4, 3)
    vertex = primitive(minors(relation.T))
    return multiplication, relation, vertex


def hilbert(mode):
    d = frame(mode)
    return [coordinates([sp.prod(p) for p in combinations_with_replacement(d, j)],
                        8*j, mode).to_DM().rank() for j in range(1, 5)]


if __name__ == '__main__':
    for kind in ['node', 'cusp']:
        a, r, v = syzygy(kind)
        print(kind, hilbert(kind), a.to_DM().rank(), max(sp.degree(p, Z) for p in v))
