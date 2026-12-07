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


if __name__ == "__main__":
    check()
    print("Both determinantal point schemes contain the universal elliptic quartic.")
