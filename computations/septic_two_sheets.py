"""Explicit sheet exchange and the residual hyperelliptic equation."""
import sympy as sp

from septic_two_gluing import pair


def exchange(b):
    x = sp.symbols("x")
    y = (b+1)*x+1
    f = x**3+6*x*x+x
    assert sp.expand(f-y*y-(x+1)*pair(b)) == 0
    # -tau sends the line with parameter b to the residual one with -b.
    difference = y/x**2-((1-b)/x+1)
    assert sp.rem(sp.cancel(x*x*difference), pair(b), x) == 0
    return sp.discriminant(pair(b), x)


def theta_action():
    z = sp.symbols("z")
    # z=d, d(tau(P))=-1/d(P). The lift on H interchanges 1 and d.
    action = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    assert action**2 == sp.eye(2)
    assert sp.expand((1-sp.I*z)*(1+sp.I*z)) == 1+z*z
    return action


def hyperelliptic():
    a, b, u, v, z = sp.symbols("a b u v z")
    # With s=u and t=v, the only possible compatibility after factoring u.
    residual = sp.Poly(v*(a*a*u*u+b*b*v*v)-z*u*u*v, u, v)
    assert residual.coeff_monomial(u*u*v) == a*a-z
    return residual.coeff_monomial(v**3)


if __name__ == "__main__":
    print([exchange(b) for b in (2, -2)])
    print(theta_action(), hyperelliptic())
