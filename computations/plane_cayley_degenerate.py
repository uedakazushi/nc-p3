"""A fibre with four simple and two double base points in the same octad."""

from math import comb
from sympy import Matrix, groebner, symbols

X = x, y, z = symbols('x y z')
G = Matrix([x*x, y*y, z*z+2*x])
U = Matrix([1, 1, 2])
JAC = G.jacobian(X)


def fibre():
    return [(a, b, c) for a in (1, -1) for b in (1, -1)
            for c in ((0,) if a == 1 else (2, -2))]


def ranks():
    return [JAC.subs(dict(zip(X, p))).rank() for p in fibre()]


def leading():
    gb = groebner(list(G-U), *X, order='grlex')
    return [p.LM(order=gb.order).exponents for p in gb.polys]


def symmetric_section(n, invariant=True):
    """Koszul character of the three invariant hyperplanes."""
    def term(i):
        r = comb(n-i+3, 3)
        return r*(r+(1 if invariant else -1))//2

    return sum((-1)**i*comb(3, i)*term(i) for i in range(min(3, n)+1))


if __name__ == '__main__':
    print('leading exponents:', leading())
    print('ranks at the six points:', ranks())
    print('invariant and odd Hilbert functions:',
          [(symmetric_section(i), symmetric_section(i, False)) for i in range(6)])
