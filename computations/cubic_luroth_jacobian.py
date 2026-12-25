"""Discriminant forms of index-three pencils and Brauer kernels."""
from fractions import Fraction
from itertools import product
import sympy as sp

# Denote by c=(1,d) a lift in a hyperbolic plane, of square 2d.
U = sp.Matrix([[0, 1], [1, 0]])


def lattices(d):
    c = sp.Matrix([1, d])
    k = sp.Matrix([[0, 1], [3, -d]])
    ns = sp.Matrix([[0, 3], [3, 2*d]])
    return c, k, ns, k.T*U*k


def discriminant(g):
    # Representatives in the ambient rational plane modulo the chosen basis.
    dual = g.inv()
    values = {}
    for v in product(range(9), repeat=2):
        u = (dual*sp.Matrix(v)).applyfunc(lambda x: x % 1)
        values[tuple(u)] = Fraction((u.dot(g*u)/2) % 1)
    return values


def exponent(values):
    return sp.ilcm(*(x.q for v in values for x in v))


def match(ns, ker):
    a = discriminant(ns)
    b = discriminant(ker)
    # The coordinate map diag(-1,1) reverses the sign of the pairing.
    return len(a) == len(b) and all(b[(-x % 1, y)] == (-v) % 1 for (x, y), v in a.items())


def square_two(d):
    return [a for a in range(3) if (d+3*a) % 9 == 1]


if __name__ == '__main__':
    for d in range(3):
        c, k, ns, ker = lattices(d)
        print('norm, exponent, anti-isometry, degree-three lift modulo 3:',
              d, exponent(discriminant(ker)), match(ns, ker), square_two(d))
