"""Invariants of the universal marked elliptic curve and the triple ambiguity."""
from math import factorial
import sympy as sp
from ore_iterates import d, u, pair

x, z, j = sp.symbols("x z j")


def modular():
    # y^2 = X^3 + X^2 + x X
    c4 = 16-48*x
    delta = 16*x**2*(1-4*x)
    return sp.factor(c4**3/delta)


def inverse_j():
    a, b = modular().as_numer_denom()
    return sp.Poly(a-j*b, x)


def triple():
    a, b = pair(3)
    inverse = sp.Poly(a-z*b, u)
    assert inverse.degree() == 2
    assert not inverse.discriminant().equals(0)
    return inverse.degree()*inverse_j().degree()**3*factorial(3)


if __name__ == "__main__":
    print("j, inverse discriminant, unordered triple", modular(),
          sp.factor(inverse_j().discriminant()), triple())
