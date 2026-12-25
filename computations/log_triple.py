"""Interpolation, first variation and change of charts for a triple collision."""
from sympy import Matrix, cancel, expand, prod, symbols

p, q, a, l, s, t, w, Y, Z = symbols("p q a lambda s t w Y Z")
roots = (p, q, -p-q)


def interpolation():
    v = Matrix([[1, r, r**2] for r in roots])
    weights = Matrix([l/3+a/prod(r-j for j in roots if j != r) for r in roots])
    moments = (v.T*weights).applyfunc(cancel)
    b = [cancel(v.det()*(r-l/3)) for r in weights]
    return moments, b, cancel(-l*v.det()/prod(b))


def variation():
    # Newton sums of roots of X^3-uX-v are 2u and 3v.
    x = symbols("X")
    z = x*Y+x**2*Z
    terms = expand(z-z**2/2+z**3/3-z**4/4)
    r = terms.coeff(x, 2)
    return 2*r, 3*terms.coeff(x, 3), expand(terms.coeff(x, 4)+r**2)


def flip(u=t, v=s, d=w):
    return u, u*v, -u*(1+v), -u*v*(1+v)*d


def ratio(u=t, v=s, d=w):
    a, b, c, r = flip(u, v, d)
    return cancel(r/(a*b*c))


if __name__ == "__main__":
    print("Moments and differences", interpolation())
    print("First variation and obstruction", variation())
    print("Chart coordinate", ratio(), ratio(s*t, 1/s, s**2*w))
