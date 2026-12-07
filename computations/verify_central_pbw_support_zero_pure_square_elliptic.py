"""Verify both determinantal inclusions for the smooth elliptic normal quotient."""

import sympy as sp
from sympy.polys.domains import QQ

from verify_central_pbw_support_zero_pure_square_exception_quotient import (
    elliptic_equations, minors, point_matrix, quadrics,
)
from verify_central_pbw_support_zero_pure_square_exception_koszul import INDEPENDENT
from verify_central_pbw_support_zero_pure_square_surface_group import CLASSES


def check():
    h, x, y = sp.symbols("h x y")
    coords = sp.symbols("a b c f")
    discriminant = (x*x-1)*(x*x-h**4)/(x*x)
    kappa = -h/(2*x)
    field = QQ.frac_field(h, x)
    curve = sp.groebner([y*y-discriminant, *elliptic_equations(coords, kappa)],
                        *coords, y, domain=field)
    values = (h, h*h, h*h/x, 1, x+y, x-y)
    cuts = {source: [(word[2:], values[label]) for word, label in CLASSES.items()
                      if word[:2] == source] for source in INDEPENDENT}
    normal = quadrics(h, x+y, x-y, lambda a, b: sp.cancel(a/b))
    relations = [cuts[source] for source in INDEPENDENT]+normal
    for reverse in (False, True):
        matrix = point_matrix(relations, coords, reverse)
        for determinant in minors(matrix, 4):
            assert curve.reduce(determinant)[1] == 0


def check_intrinsic_curve_relations():
    a, b, c, d = sp.symbols("a b c d")
    h, square, e, p, q = sp.symbols("h square e p q")
    values = (h, square, e, 1, p, q)
    cuts = {source: [(word[2:], values[label]) for word, label in CLASSES.items()
                      if word[:2] == source] for source in INDEPENDENT}
    relations = [cuts[source] for source in INDEPENDENT]
    forward = point_matrix(relations, (a, b, c, d), False)
    backward = point_matrix(relations, (a, -b, c, -d), True)
    assert forward[:2, :] + backward[:2, :] == 2*sp.Matrix([
        [h*a, 0, h*c, 0], [c, 0, a, 0],
    ])
    assert forward[:2, :] - backward[:2, :] == 2*sp.Matrix([
        [0, d, 0, b], [0, h*b, 0, h*d],
    ])
    assert sp.expand(forward[[2, 4], [0, 2]].det() - square*(b*b-d*d)) == 0


if __name__ == "__main__":
    check()
    check_intrinsic_curve_relations()
    print("Both determinantal point schemes contain the universal elliptic quartic.")
