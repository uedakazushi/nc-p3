"""Exact checks for the genus-two pencils with two fixed marked Pryms."""

from itertools import combinations, product

import sympy as sp

x, v, q, lam = sp.symbols("x v q lam")


def check(f):
    if sp.cancel(f) != 0:
        raise AssertionError(sp.factor(f))


def b(t):
    t = sp.sympify(t)
    return (1-t)**2/(16*t)


def cross(q, lam, v):
    return (1-v)*(q-lam*v)/((1-lam*v)*(q-v))


def gram(q, lam, v):
    """Use all three ordered pairs I, J, K and discriminant polar form."""
    q, lam, v = map(sp.sympify, (q, lam, v))
    mat = sp.Matrix([[0, 1, 0], [1, -1-q, q], [1, -v*(1+lam), lam*v*v]])
    mat = sp.diag(1, 1/(1-q), 1/(v*(1-lam))) * mat
    bilinear = sp.Matrix([[0, 0, -2], [0, 1, 0], [-2, 0, 0]])
    return (mat*bilinear*mat.T).applyfunc(sp.cancel)


def verify_triple():
    f = cross(q, lam, v)
    s = lam*v+q/v
    check(f-(s-q-lam)/(s-1-q*lam))
    check(f-cross(q, lam, q/(lam*v)))
    check(f-cross(lam, q, 1/v))
    for parameter in (q, lam):
        check((f*cross(q, lam, -v)).subs(parameter, -1)-1)
    g = gram(q, lam, v)
    for i in range(3):
        check(g[i, i]-1)
    for (i, j), t in zip(combinations(range(3), 2), (q, lam, f)):
        check(g[i, j]**2-1-1/(4*b(t)))
    check(g[1, 2]-(1+f)/(1-f))
    check(g.det()+4*(lam*v**2-q)**2/((1-q)*(1-lam)*v)**2)
    return sp.factor(g.det())


def verify_constants():
    """Exactly two of the fifteen quartets have constant moduli."""
    pts = [(0, 1), (1, 0), (1, 1), (q, 1), (v, 1), (lam*v, 1)]

    def det(i, j):
        a, b = pts[i]
        c, d = pts[j]
        return a*d-b*c

    fixed = []
    for i, j, k, h in combinations(range(6), 4):
        r = sp.cancel(sp.sympify(det(i, k)*det(j, h))/(det(i, h)*det(j, k)))
        if not r.has(v):
            fixed.append((i, j, k, h))
    assert fixed == [(0, 1, 2, 3), (0, 1, 4, 5)]
    return fixed


def even_set(indices):
    """Binary even subsets of six letters modulo complement."""
    mask = sum(1 << i for i in indices)
    assert not mask.bit_count() % 2
    return min(mask, mask ^ 63)


def span(cards):
    out = {0}
    for c in cards:
        out |= {min(t ^ c, t ^ c ^ 63) for t in out}
    return out


def verify_cycles():
    # Letters: 0, infinity, 1, q, v, lv.
    cards = [even_set(pair) for pair in product((2, 3), (4, 5))]
    assert all(sum((a & b).bit_count() % 2 for b in cards) == 2 for a in cards)
    inner = even_set((0, 5))
    assert even_set((2, 4)) == min(
        even_set((1, 3)) ^ inner, even_set((1, 3)) ^ inner ^ 63)
    assert len(span(cards)) == 8 and len(span(cards+[inner])) == 16
    return len(span(cards)), len(span(cards+[inner]))


def verify_split():
    z = sp.Symbol('z')
    a, d = z+1/z, z/q+q/z
    u = x+1/x
    y2 = x*(x*x-a*x+1)*(x*x-d*x+1)
    vals = []
    for e in (1, -1):
        check(y2*(x+e)**2/x**4-(u+2*e)*(u-a)*(u-d))
        t = (z+e*q)**2/(q*(z+e)**2)
        check(t-(d+2*e)/(a+2*e))
        vals.append(t)
    check((vals[0]*vals[1]).subs(q, -1)-1)


if __name__ == '__main__':
    print('Gram determinant', verify_triple())
    print('Constant quartets', verify_constants())
    print('Binary span sizes', verify_cycles())
    verify_split()
    print('Elliptic quotients OK')
