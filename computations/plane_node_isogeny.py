"""Jet equations for a local map taking open sets of lines into lines."""
import sympy as sp


def jet():
    x, y = sp.symbols("x y")
    a, b, c, d, e, f = sp.symbols("a b c d e f")
    acceleration = (a*x*x+2*b*x*y+c*y*y, d*x*x+2*e*x*y+f*y*y)
    return sp.Poly(x*acceleration[1]-y*acceleration[0], x, y).coeffs()


def mixed():
    u, w, ux, uy, wx, wy = sp.symbols("u w ux uy wx wy")
    p = sp.Matrix([1, 0])
    q = sp.Matrix([0, 1])
    xx, xy, yy = 2*u*p, w*p+u*q, 2*w*q
    first = 2*uy*p+2*u*xy-(wx*p+w*xx+ux*q+u*xy)
    second = 2*wx*q+2*w*xy-(wy*p+w*xy+uy*q+u*yy)
    return sp.solve(list(first)+list(second), (ux, uy, wx, wy))


if __name__ == "__main__":
    print("cubic coefficients", jet())
    print("mixed partials", mixed())
