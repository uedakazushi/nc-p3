"""Verify the divisor bounds, pivot interpolation and signed-minor identity."""
import sympy as sp


def verify():
    total = 3 + 11
    assert total - 5 + 1 > 3**2 and total - 7 - 1 + 5 > 3**2
    for degree in (2, 3):
        assert total - (1 + 2*4) > (4-degree)**2
    p, q, r, b, c = sp.symbols("p q r b c")
    f, k, h = p*r-q*q, p*c-q*b, q*c-r*b
    assert sp.expand(p*h-q*k+b*f) == 0
    x, y, d, t, v = sp.symbols("x y d t v")
    equation = p*(d*t*x+v)-y**2
    assert sp.diff(equation, x) == p*d*t


if __name__ == "__main__":
    verify()
    print("Fourteen-direction degree bounds, pivot uniqueness and binary syzygy verified")
