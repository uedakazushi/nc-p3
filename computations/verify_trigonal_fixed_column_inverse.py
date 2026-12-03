"""Exact checks of the fixed-column inverse in all five cubic Jordan types."""

from functools import reduce

import sympy as sp


u, v = sp.symbols("u v")
h, x, b, c = sp.symbols("h x b c")
p, q, j, k = sp.symbols("p q j k")
input_point = sp.Matrix([h, x, b, c])
xyz = input_point[1:, :]


def verify(pencil, degree, a0, a1, ell):
    r0 = pencil.diff(u)
    r1 = pencil.diff(v)
    z = sp.Matrix([j, k, -a0*p - a1*q - ell[0]*j - ell[1]*k])
    old = sp.Matrix.vstack(sp.Matrix([p, q]), z)
    l1 = a0*h + (ell*r0*xyz)[0]
    l2 = a1*h + (ell*r1*xyz)[0]
    directions = sp.Matrix([-l2, l1])
    if directions.jacobian(input_point).rank() < 2:
        return False
    fill = dict(zip((u, v), directions))
    forward = sp.Matrix.vstack(directions*h, pencil.xreplace(fill)*xyz)
    adj = pencil.adjugate()
    divisor = reduce(sp.gcd, adj)
    minor = sp.cancel(pencil.det()/divisor)
    assert sp.Poly(minor, u, v).total_degree() == degree
    primitive = adj.applyfunc(lambda value: sp.cancel(value/divisor))
    target = {u: p, v: q}
    inverse = sp.Matrix.vstack(sp.Matrix([minor.xreplace(target)]),
                               primitive.xreplace(target)*z)
    assert sp.Poly(reduce(sp.gcd, inverse), p, q, j, k).total_degree() == 0
    back = dict(zip(input_point, inverse))
    forth = dict(zip((p, q, j, k), forward))
    factor = sp.cancel(directions[0].xreplace(back)/p)
    assert sp.denom(factor) == 1
    checks = [inverse.xreplace(forth) - h**(degree-1)*minor.xreplace(fill)*input_point,
              forward.xreplace(back) - minor.xreplace(target)*factor*old,
              sp.Matrix([factor.xreplace(forth) - h**(degree-2)*minor.xreplace(fill)])]
    assert all(sp.expand(value) == 0 for check in checks for value in check)
    return True


def run():
    pencils = [(sp.diag(u, v, u+v), 3),
               (sp.Matrix([[u, v, 0], [0, u, 0], [0, 0, v]]), 3),
               (sp.Matrix([[u, v, 0], [0, u, v], [0, 0, u]]), 3),
               (sp.diag(u, u, v), 2),
               (sp.Matrix([[u, v, 0], [0, u, 0], [0, 0, u]]), 2)]
    for pencil, degree in pencils:
        for a0, a1 in [(2, 3), (0, 1), (1, 0), (0, 0)]:
            assert verify(pencil, degree, a0, a1, sp.Matrix([[1, 2, 1]]))
    print("PASS: primitive inverse and three polynomial identities on 20 projected pencils")


if __name__ == "__main__":
    run()
