"""Sections, marked Poncelet periods and the six hexagon parameters."""
from math import gcd
from sympy import cancel, factor, symbols

l = symbols("lambda")
triangles = l**2-162*l-351
hexagons = (l-1)*(5*l+27)*(l**2+174*l+81)*(13*l**2+54*l+189)


def triple(x):
    return 3*x**4-4*(1+l)*x**3+6*l*x**2-l**2


def twice():
    return -(9-l)**2/(48*(l+3))


def sixth():
    return cancel(triple(twice())*1769472*(l+3)**4)


def intersection(n):
    if n < 1:
        raise ValueError("positive multiple required")
    return (n*n-2+n % 2)//2


def primitive(n):
    if n < 3:
        raise ValueError("polygon requires at least three sides")
    return sum(gcd(i, j, n) == 1 for i in range(n) for j in range(n))//4


if __name__ == "__main__":
    print("Sixth multiple", factor(sixth()))
    print("Cusp derivative", triple(twice()).diff(l).subs(l, 1))
    print("Primitive multiplicities", {i: primitive(i) for i in range(3, 13)})
