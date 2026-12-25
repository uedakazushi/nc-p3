"""Picard bundle degrees and two distinct gluing divisors."""
import sympy as sp


def degrees(n, j):
    # Pull back through multiplication by n and normalize at the zero point.
    return sp.Rational(-n*n*j*j, n*n)


def chern():
    v = degrees(2, 1)
    w = degrees(6, 2)/2
    i = degrees(2, 1)
    return v, w, i, -4*v+2*(w-i)


def pair(b):
    x, y = sp.symbols("x y")
    f = x**3+6*x*x+x
    assert f.subs(x, -1) == b*b
    d = (y-b*x)/(x+1)
    dt = d.subs({x: 1/x, y: -y/x**2}, simultaneous=True)

    def zero(expr):
        num = sp.cancel(expr).as_numer_denom()[0]
        return sp.rem(num, y*y-f, y) == 0

    assert zero(d*dt+1)
    left = (y+x)*(1-d)**2
    transformed = (-y+x)*(-(1+d)**2)
    assert zero((left-transformed)/2+x*x+d*d)
    line = (b+1)*x+1
    residual = sp.Poly(sp.cancel((f-line**2)/(x+1)), x)
    branch = sp.Poly(x*x+5*x+1, x)
    assert residual.is_sqf and residual.eval(-1) != 0 and residual.eval(0) != 0
    assert branch.is_sqf and residual.gcd(branch).degree() == 0
    return residual.as_expr()


if __name__ == "__main__":
    print("degrees and length", chern())
    for b in (2, -2):
        print("b", b, pair(b))
