"""Six branch points, the fourfold etale cover and polarization indices."""
import math

import sympy as sp


def branch_example():
    # E: y^2=x^3-x. The conic y^2+x-2 cuts out x^3=2.
    x = sp.symbols("x")
    a, b = (x*x+1)**2, 4*x*(x*x-1)
    branch = sp.Poly(x**3-2, x)
    pulled = sp.Poly(a**3-2*b**3, x)
    for form in (branch, pulled):
        assert form.is_sqf
        assert form.gcd(sp.Poly(b, x)).degree() == 0
    return 2*branch.degree(), 2*pulled.degree()


def polarization(g=3):
    # Glue the two order-two discriminant groups in a product with E.
    j = sp.Matrix([[0, 1], [-1, 0]])
    m = 2*g+2
    form = sp.diag(*([j]*(g-1)+[2*j, 2*j]))
    change = sp.eye(m)
    for k in range(2):
        change[:, m-4+k] = (change[:, m-4+k]+(-1)**k*change[:, m-2+k])/2
    target = change.T*form*change
    assert all(v.is_Integer for v in target)
    assert target.det() == 1
    inclusion = change.inv()[:, :-2]
    assert inclusion.T*target*inclusion == form[:-2, :-2]
    assert abs(inclusion[-2:, -2:].det()) == 1
    return 1/change.det(), form[:-2, :-2].det(), form[-2:, -2:].det()


def base_curve():
    cube = math.factorial(3)*2
    degree = 2*cube//4
    return cube+1, 1+cube//4, degree


if __name__ == "__main__":
    print("branches", branch_example())
    print("gluing", polarization())
    print("genera and dual degree", base_curve())
