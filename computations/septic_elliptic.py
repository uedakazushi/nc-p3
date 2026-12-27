"""Elliptic data from the bielliptic septic component Bi_7, and the converse double cover.

Coordinates on the genus-one curve are r,u,s,v. The first and second pairs
are the two eigenspaces. All inputs to the geometric routines are rational.
"""

from dataclasses import dataclass

import sympy as sp

from septic_category import category
from septic_inverse import Outside

x, y = sp.symbols("x y")
TAU = sp.diag(1, 1, -1, -1)
DEGREES = {(0, 0): (4,), (0, 1): (4,), (0, 2): (2, 2),
           (1, 1): (3, 1), (1, 2): (2, 1, 1), (2, 2): (1, 1, 1, 1)}


def coefficients(form):
    b = sp.Poly(form, x, y)
    return tuple(b.coeff_monomial(m) for m in (x*x, x*y, y*y))


def resultant(first, second):
    """Homogeneous resultant including a possible common point at infinity."""
    a, b, c = coefficients(first)
    d, e, f = coefficients(second)
    return (a*f-c*d)**2 - (a*e-b*d)*(b*f-c*e)


def blocks(z, a, b, c):
    f, _, g, _, d, e, _, _ = z
    return sp.diag(sp.Matrix([[-d*c-g*b, -a/2], [-a/2, -c/4]]),
                   sp.Matrix([[-e*c+f*a, b/2], [b/2, c/4]]))


def determinants(pencil):
    return tuple(sp.expand(4*block.det()) for block in
                 (pencil[:2, :2], pencil[2:, 2:]))


def kind(block, det):
    a, b, c = coefficients(det)
    if b*b-4*a*c:
        return 0
    # Dimension one means that the singular member is the zero matrix.
    rank = sp.Matrix.hstack(*(block.diff(z).reshape(4, 1) for z in (x, y))).rank()
    return 3-rank


@dataclass
class EllipticData:
    """Two invariant quadrics, a point, and the branch section modulo the pair."""

    first: sp.Matrix
    second: sp.Matrix
    point: sp.Matrix
    branch: sp.Matrix

    def profile(self):
        """Validate the marked data. Return the pair of types, number of nodes and component degrees."""
        p = self.point
        if p.shape != (4, 1) or any(v.is_Rational is not True for v in p):
            raise ValueError("Expected a rational point in four coordinates")
        if p.row_join(TAU*p).rank() < 2:
            raise Outside("The marked point cannot be fixed")
        for m in (self.first, self.second, self.branch):
            if (m.shape != (4, 4) or m != m.T or
                    any(v.is_Rational is not True for v in m)):
                raise ValueError("Expected rational symmetric matrices of size four")
            if (p.T*m*p)[0]:
                raise Outside("The marked point does not lie on the three quadrics")
        pencil = self.first*x + self.second*y
        if TAU*pencil*TAU != pencil:
            raise Outside("The defining pencil must be invariant pointwise")
        d, e = determinants(pencil)
        if not sp.expand(resultant(d, e)):
            raise Outside("Common discriminant root")
        # Vanishing of both contractions at p is equivalent to the product
        # of the two lines of eigensections through the marked pair.
        if (self.branch - TAU*self.branch*TAU)*p != sp.zeros(4, 1):
            raise Outside("Anti-invariant part outside the allowed line")
        if sp.Matrix.hstack(self.first*p, self.second*p, self.branch*p).rank() < 3:
            raise Outside("The marked zero is not simple")
        pair = tuple(sorted([kind(pencil[:2, :2], d), kind(pencil[2:, 2:], e)]))
        return pair, sum(pair), DEGREES[pair]

    def canonical(self):
        """Add the square root coordinate and recover the marked canonical curve."""
        self.profile()
        return ([sp.diag(self.first, 0), sp.diag(self.second, 0),
                 sp.diag(-self.branch, 1)],
                [v.col_join(sp.zeros(1, 1)) for v in (self.point, TAU*self.point)])

    def category_key(self):
        return category(*self.canonical())


def from_chart(values):
    z = tuple(map(sp.Rational, values))
    f, p, g, q, d, e, t, lam = z
    if not (p or q or t):
        raise Outside("No invariant section H")
    a, b, c = sum((var*v for var, v in zip((x, y),
                  sp.Matrix([[-p, q, t]]).nullspace(), strict=True)), sp.zeros(3, 1))
    pencil = blocks(z, a, b, c)
    r, u, s, v = letters = sp.symbols("r u s v")
    if t:
        H = ((v*v-u*u)/4-d*r*r-e*s*s)/t
    elif p:
        H = (r*u-f*s*s)/p
    else:
        H = (s*v-g*r*r)/q
    data = EllipticData(pencil.diff(x), pencil.diff(y), sp.Matrix([0, 1, 0, 1]),
                        sp.hessian(H-lam*r*s, letters)/2)
    data.profile()
    return data


def check_norm():
    """Compare the homogeneous resultant to the original AS norm on three charts."""
    from verify_septic_twist_classes import V, DELTA
    _, p, _, q, _, _, t, _ = V
    for a, b, c, unit in ((t*x, t*y, p*x-q*y, t),
                           (t*x+q*y, p*y, p*x, p),
                           (-q*y, -t*x-p*y, q*x, q)):
        assert sp.expand(t*c-p*a+q*b) == 0
        res = resultant(*determinants(blocks(V, a, b, c)))
        assert sp.Poly(res, *V) == DELTA*sp.Poly(unit**4, *V)


if __name__ == "__main__":
    check_norm()
    print("Resultant equals the norm times the fourth power on all three charts.")
