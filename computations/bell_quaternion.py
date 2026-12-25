"""Clifford multiplication of the even color components of the Bell model."""
from itertools import product

from sympy import Poly, cancel, expand, factor, symbols, sympify

if __package__:
    from .bell_center import A as a, B as b, U, blocks, clean, crossings
else:
    from bell_center import A as a, B as b, U, blocks, clean, crossings


c, d = symbols("c d")
A, B, C, D = symbols("A B C D")


def coefficients(u=U, double=False):
    if double:
        return 4*A**2+B**2, C*D, 0
    v = 2-u
    p, q = u*A+B, v*C+D
    return p**2+4*(1-u)*A*B, q**2+4*(1-v)*C*D, p*q


def discriminant(u=U, double=False):
    f, g, h = coefficients(u, double)
    return factor(f*g-h*h)


def cross_twice(p, q, ts):
    """Move the two y-letters to the left, switching the starting vertex."""
    pairs = [blocks(t) for t in ts]

    def move(r, start):
        x, y = pairs[start]
        z, w = pairs[1-start]
        m = Poly(cancel(r), a, b)
        return clean(m.nth(2, 0)*z*x + m.nth(1, 1)*w*x + m.nth(0, 2)*w*y)

    n = Poly(q, c, d)
    first = move(p, 0)
    second = {(i, k): move(first[i, k], 1) for i, k in product(range(2), repeat=2)}
    return factor(sum(n.nth(2-i-j, i+j)*(c, d)[k]*(c, d)[l]*second[i, k][j, l]
                      for i, j in [(0, 0), (0, 1), (1, 1)]
                      for k, l in product(range(2), repeat=2)))


def verify(u=U, double=False):
    if double:
        u = 2
    v = 2-u
    z = {A: a*(a-b), B: b*(b-u*a), C: c*(c-d), D: d*(d-v*c)}
    if double:
        z.update({C: c*c, D: d*d})
    p = (2*(1-u)*a*b-u*A-B).subs(z)
    q = c*d if double else (2*(1-v)*c*d-v*C-D).subs(z)
    f, g, h = coefficients(u, double)
    assert expand(p*p-f.subs(z)) == expand(q*q-g.subs(z)) == 0
    r = cross_twice(p, q, crossings(u, double))
    assert expand(r+p*q-2*sympify(h).subs(z)) == 0
    return discriminant(u, double)


if __name__ == "__main__":
    print("symbolic", verify())
    print("one collision", verify(2))
    print("two collisions", verify(double=True))
