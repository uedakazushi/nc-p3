"""Uniform square satellite H6 cubic ideal and residual-module identities."""
from itertools import product

import sympy as sp


def square_residual_data():
    A, B, C, D, E, F, rho = sp.symbols("A B C D E F rho")
    e, p, a = sp.symbols("e p a")
    P, J = sp.symbols("P J")
    h = sp.Matrix([1, e, e**2, 4*p + 3*e**3])
    affine = {A: a, J: e*p + e**4, P: p, D: e**2, E: e, F: 1}
    generator = (p - e**3 + rho*e**2)**2 - 4*(e-rho)*a

    # Each row of the table gives the coefficients of 1, rho and rho^2.
    cubic_parts = sp.Matrix([
        [-4*A*E*F + J*D*F + P**2*F - 3*P*D*E,
         4*A*F**2 - 2*J*E*F + 4*P*D*F,
         J*F**2 - P*E*F],
        [-4*A*D*F - 3*J*P*F + J*D*E + 4*P**2*E,
         4*A*E*F - 2*J*D*F + 4*P*D*E,
         J*E*F - P*D*F],
        [-4*A*D*E + J**2*F - 4*J*P*E + 4*P**2*D,
         4*A*D*F + 4*J*P*F - 2*J*D*E - 4*P**2*E,
         J*D*F - P*D*E],
        [-12*A*J*F - 4*A*P*E + 3*J**2*E - 8*J*P*D + 4*P**3,
         16*A*P*F + 12*A*D*E - 6*J**2*F + 10*J*P*E + 4*P**2*D,
         J*P*F + 3*J*D*E - P**2*E]
    ])
    cubics = cubic_parts*sp.Matrix([1, rho, rho**2])
    assert all(sp.expand(x) == 0 for x in cubics.subs(affine) - generator*h)
    assert cubics.subs({D: 0, E: 0, F: 0}) == sp.Matrix([0, 0, 0, 4*P**3])
    assert all(sp.Poly(x, A, J, P, D, E, F).is_homogeneous for x in cubics)
    original = {P: C + rho*D, J: 2*B - rho*C}
    assert sp.expand((J*F - P*E - D**2).subs(original) -
                     (2*B*F - C*E - rho*C*F - D**2 - rho*D*E)) == 0

    # On the original V=1 chart the rational inverse is t=1/e and
    # U = 1+(C-e^3+2rho*e^2)/(2e^2(e-rho)).
    t, u = sp.symbols("t u")
    source = {A: (1-rho*t)*(u-1)**2,
              B: t*(1-rho**2*t**2)*u,
              C: 2*t**2*(1-rho*t)*u-t**2,
              D: t**3, E: t**4, F: t**5}
    ep = sp.cancel(source[E]/source[F])
    pp = sp.cancel((source[C]+rho*source[D])/source[F])
    ap = sp.cancel(source[A]/source[F])
    inverse_u = 1+(p-e**3+rho*e**2)/(2*e**2*(e-rho))
    assert sp.cancel(inverse_u.subs({p: pp, e: ep}) - u) == 0
    assert sp.cancel(generator.subs({p: pp, e: ep, a: ap})) == 0

    syzygies = sp.Matrix([
        [E, -F, 0, 0], [0, E, -F, 0], [D, 0, -F, 0], [0, D, -E, 0],
        [4*P, 0, 3*E, -F], [0, 4*P, 3*D, -E],
        [4*J, 0, -D, -E], [0, 3*J, P, -D]
    ])
    assert all(sp.expand(x) == 0 for x in syzygies.subs(affine)*h)
    center = {A: 0, F: 0, J: 0, P: D}
    center_relations = syzygies.subs(center)
    coeffs = sp.Matrix([[center_relations[i,j].coeff(var)
                         for var,j in product([E,D], range(4))] for i in range(8)])
    assert abs(coeffs.det()) == 12
    assert ((D*F-E**2).subs(center), (J*F-P*E-D**2).subs(center)) == (
        -E**2, -D**2-D*E)
    assert h.jacobian([e,p,a])[1:, :].rank() == 2
    assert h.jacobian([e,p,a]).extract([1,3], [0,1]).det() == 4
    return {"square_unimodular_constant": int(coeffs.det()),
            "square_four_cubics": True, "square_residual_differential_rank": 2}


if __name__ == "__main__":
    print(square_residual_data())
