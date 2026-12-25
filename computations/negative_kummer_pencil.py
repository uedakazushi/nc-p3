"""The Kummer ordinate of a two-sheet difference on the Legendre pencil."""
import sympy as sp

p, r, k, z, D, U = sp.symbols('p r k z D U')


def mark(p, r):
    return -(p-1)*(p-r)/p


def ordinate(r, k):
    return sp.Rational(1, 2)*(1+r)-(k+(1-r)**2/k)/4


def tangent(p, r):
    x = sp.Symbol('x')
    F = x*(x-1)*(x-r)
    square = (F.diff(x)**2/(4*F)).subs(x, p)
    return square+1+r-2*p


def checks():
    yield tangent(p, r)-ordinate(r, mark(p, r))
    yield mark(r/p, r)-mark(p, r)
    yield mark(r*(p-1)/(p-r), r)*mark(p, r)-(1-r)**2
    yield ordinate(r, k)-ordinate(r, (1-r)**2/k)
    yield ordinate(1/r, k/r)-ordinate(r, k)/r


def boundary():
    t, ell = sp.symbols('t ell')
    return [sp.factor(sp.cancel(ordinate(1+t, K)).subs(t, 0))
            for K in (t*ell, k, t**2/k)]+[sp.factor(ordinate(0, k))]


def coordinates(U):
    return -2*(U+1)/(U-1), 2-4/U


def diagonal():
    A = ((D+1)/(D-1))**2
    return sp.cancel(2*(A+1)/(A-1))


if __name__ == '__main__':
    assert all(sp.cancel(f) == 0 for f in checks())
    print('sections:', boundary())
    h = z/(1-z)**2
    print('traces:', sp.factor(coordinates(1+4*h)[0]),
          sp.factor(coordinates(-4*h)[1]))
    print('digon:', diagonal())
