"""Integral reduction by the four spherical classes of a twisted quartic K3.

Input triples are coordinates in the basis (e, H, u), not ordinary
Mukai vectors. Products act first by their rightmost factor.
"""

from itertools import product

import sympy as sp

GRAM = sp.ImmutableMatrix([[-2, -2, -4], [-2, 4, 0], [-4, 0, 0]])
SHIFT = sp.ImmutableMatrix([[1, 0, 0], [1, 1, 0], [0, 1, 1]])


def root(i):
    return (1, i, i*(i-1)//2)


def pair(v, w):
    a, b, c = v
    d, e, f = w
    return -2*a*d-2*(a*e+b*d)-4*(a*f+c*d)+4*b*e


def reflection(i):
    r = sp.Matrix(root(i))
    return sp.eye(3)+r*r.T*GRAM


def reflect(v, i):
    r = root(i)
    n = pair(v, r)
    return tuple(x+n*y for x, y in zip(v, r))


def reduce_vector(v):
    """Return a terminal vector and the reflections in application order."""
    if pair(v, v) not in (-2, 0) or not any(v):
        raise ValueError('need a root or a nonzero isotropic vector')
    steps = []
    while v[0]:
        a, c, _ = v
        j, rem = divmod(c, a)
        i = j+int(abs(2*rem) > abs(a))
        if abs(a) == 1 and pair(v, v) == -2:
            if a < 0:
                v = reflect(v, i)
                steps.append(i)
            assert v == root(i)
            break
        w = reflect(v, i)
        assert abs(w[0]) < abs(a)
        steps.append(i)
        v = w
    return v, steps


def orbit(v):
    w, _ = reduce_vector(v)
    if not w[0]:
        raise ValueError('an isotropic vector does not specify a vertex')
    return w[1] % 4


def sample(n):
    """Positive leading coordinate at most n and second coordinate in [-n,n]."""
    for a, c, e in product(range(1, n+1), range(-n, n+1), range(2)):
        d, rem = divmod(e-a*a-2*a*c+2*c*c, 4*a)
        if not rem:
            yield (a, c, d)


def verify(n=40):
    product_matrix = sp.eye(3)
    for i in range(4):
        product_matrix = product_matrix*reflection(i)
    assert product_matrix == SHIFT**(-4) and (reflection(0)*SHIFT)**4 == sp.eye(3)
    totals = [0, 0]
    adjacent = set()
    for v in sample(n):
        e = -pair(v, v)//2
        totals[e] += 1
        w, _ = reduce_vector(v)
        if e:
            j = orbit(w)
            for i in range(4):
                if abs(pair(root(i), v)) == 4:
                    adjacent.add((i, j))
        else:
            assert w[0] == w[1] == 0
    return totals, sorted(adjacent)


if __name__ == '__main__':
    print('Determinant:', GRAM.det())
    print('Product of the four reflections:', (SHIFT**(-4)).tolist())
    counts, edges = verify()
    print('Reduction samples (isotropic, spherical):', counts)
    print('Adjacency:', edges)
