"""Binary quartic discriminants on a line and the two contact orders."""

import sympy as sp

x, y, t = sp.symbols('x y t')


def invariants(form):
    f = sp.Poly(form, x, y)
    if f.total_degree() != 4 or not f.is_homogeneous:
        raise ValueError("expected a homogeneous quartic")
    a, b, c, d, e = [f.coeff_monomial(x**i*y**(4-i)) for i in range(4, -1, -1)]
    I = 12*a*e - 3*b*d + c**2
    J = 72*a*c*e + 9*b*c*d - 27*a*d**2 - 27*b**2*e - 2*c**3
    return sp.expand(I), sp.expand(J), sp.cancel((4*I**3-J**2)/27)


def j_value(form):
    I, _, delta = invariants(form)
    return sp.cancel(256*I**3/delta)


def orders(form):
    I, _, delta = invariants(form)
    first = lambda z: min(i for (i,), _ in sp.Poly(z, t).terms())
    return first(delta), first(delta) - 3*first(I)


def crossing():
    return (x-t*y)*x*(x-y)*(x-2*y)


def contact():
    return (x*x-t*y*y)*(x-y)*(x-2*y)


def tetrahedron(a, b, c, d):
    """A basis in a graph chart of Gr(2,4) and the dual annihilator basis."""
    primal = x*y*(a*x+b*y)*(c*x+d*y)
    dual = (-a*x-c*y)*(-b*x-d*y)*x*y
    return sp.expand(primal), sp.expand(dual)


if __name__ == '__main__':
    print('Discriminant and pole orders:', orders(contact()), orders(crossing()))
    for form in (contact(), crossing()):
        print(sp.factor(invariants(form)[-1]))
    print('Dual charts:', [j_value(f) for f in tetrahedron(1, 2, 3, 5)])
