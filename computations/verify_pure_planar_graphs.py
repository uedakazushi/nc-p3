"""Gram invariant of the sextic and tangent conditions on the septic."""
from itertools import combinations

import sympy as s
from verify_sextic_cross_ratios import J, kron, matrices, p


def gram():
    G = kron(J, J)
    M = matrices[0]
    Z = s.Symbol("Z")
    assert s.cancel(M.det()-1) == 0
    for R in (M, M.inv().T):
        poly = (G*R.T*G*R).charpoly(Z).as_expr()
        assert s.cancel(poly-Z**4-(4/p**2-2)*Z**2-1) == 0
        assert s.factor(s.discriminant(poly, Z)) != 0
        assert set(s.solve(s.fraction(s.factor(s.discriminant(poly, Z)))[0], p)) == {-1, 1}


def septic():
    r, h, u, v, f, g, q, d, e, t, lam = s.symbols("r h u v f g q d e t lam")
    H = h*h+lam*r
    equations = s.Matrix([r*u-f-p*H, v-g*r*r-q*H,
                          v*v-u*u-4*(d*r*r+e+t*H)])
    at = {r: 0, h: 0, v: 0}
    assert equations.subs(at) == s.Matrix([-f, 0, -u*u-4*e])
    jac = equations.jacobian([r, h, u, v]).subs(at)
    assert jac == s.Matrix([[u-p*lam, 0, 0, 0], [-q*lam, 0, 0, 1],
                            [-4*t*lam, 0, -2*u, 0]])
    weights = [(1, -2, 0), (1, 0, -2), (-2, 1, 0), (0, 1, -2),
               (-2, 0, 0), (0, -2, 0), (0, 0, -2), (-1, -1, 2)]
    assert all(s.Matrix([w, z]).rank() == 2 for w, z in combinations(weights, 2))


if __name__ == "__main__":
    gram()
    septic()
    print("PASS: sextic Gram and 28 septic weight pairs, tangent chart")
