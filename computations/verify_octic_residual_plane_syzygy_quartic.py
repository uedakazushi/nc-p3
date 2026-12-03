"""Compute the plane-quartic syzygy determinant for the first fixed input octic."""
from itertools import combinations

import sympy as sp

import verify_octic_double_defect_quartic as example


def main():
    u, v = example.u, example.v
    k = sp.symbols("k")
    a, b = example.first_pair, example.second_pair
    numerator = b + k*a
    # On a smooth residual fibre u=(b+ka)/b. Homogenize to degree three
    # in u and divide out the four fixed simple v-points.
    quartics = [
        sp.Poly(sp.cancel(b**3*form.subs(u, numerator/b)/(a*b)), v)
        for form in example.inputs
    ]
    assert sp.expand(quartics[2].as_expr()-numerator**2)==0
    assert quartics[3] == k*quartics[2]
    columns = [sp.Poly(f.as_expr()*v**i, v) for f in quartics[:3] for i in (0, 1)]
    multiplication = sp.Matrix([[f.nth(i) for f in columns] for i in range(6)])
    determinant = sp.Poly(multiplication.det(method="domain-ge"), k)
    residual = sp.Poly(3*k**4+50*k**3+148*k**2+78*k-11, k)
    assert determinant.monic() == (sp.Poly(k**6,k)*residual).monic()
    assert 16-determinant.degree() == 6
    assert residual.is_irreducible and residual.discriminant() != 0
    assert residual.gcd(sp.Poly(sp.discriminant(numerator,v),k)).degree() == 0
    assert residual.gcd(sp.Poly(sp.Poly(numerator,v).nth(1),k)).degree() == 0
    assert residual.gcd(sp.Poly(sp.Poly(numerator,v).nth(2),k)).degree() == 0
    # A generic residue root is a true linear syzygy: the rank drops by
    # exactly one and the plane forms stay linearly independent.
    maximal_proper = [multiplication.extract(range(5),indices).det(method="domain-ge")
                      for indices in combinations(range(6),5)]
    assert any(sp.rem(f,residual.as_expr(),k)!=0 for f in maximal_proper)
    plane = sp.Matrix([[f.nth(i) for f in quartics[:3]] for i in range(5)])
    assert any(sp.rem(plane.extract(rows,range(3)).det(),residual.as_expr(),k)!=0
               for rows in combinations(range(5),3))
    print('PASS: endpoints each of order six, four distinct residual quartic syzygies, and no line collapse at their parameters.')


if __name__ == '__main__':
    main()
