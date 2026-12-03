"""Exact discriminants, transverse tangencies and the quadratic deck involution."""

import sympy as sp


def verify_discriminants():
    t = sp.Symbol("t")
    a, b, c, e = sp.symbols("a b c e")
    cases = [
        (a*t**2 + b*t + c, [2]),
        (a*t**2 + c, [1, 1]),
        (a*t**3 + b*t**2 + c*t + e, [4]),
        (a*t**3 + b*t**2 + e, [1, 3]),
        (a*(t**3+1) + b*t**2 + c*t, [4]),
        (a*t**4 + b*t**3 + c*t**2 + e, [1, 5]),
        (a*(t**4+1) + b*t**3 + c*t**2 + e*t, [6]),
    ]
    for polynomial, expected in cases:
        discriminant = sp.discriminant(polynomial, t)
        factors = sp.factor_list(discriminant)[1]
        assert all(mult == 1 for _, mult in factors)
        degrees = sorted(sp.Poly(poly, a, b, c, e).total_degree() for poly, _ in factors)
        assert degrees == expected
    for degree in (2, 3, 4):
        # A transverse deformation of one double root and simple residual roots.
        at_branch = t**2 * sp.prod(t-r for r in range(1, degree-1))
        discriminant = sp.discriminant(at_branch+a, t)
        assert discriminant.subs(a, 0) == 0 and discriminant.diff(a).subs(a, 0) != 0


def verify_deck():
    u, v, h, k, x, y = sp.symbols("u v h k x y")
    z = sp.Matrix([x, y])
    point = sp.Matrix([h, k, x, y])
    for pencil in [sp.diag(u, v), sp.Matrix([[u, v], [0, u]]), sp.diag(u, u)]:
        r0, r1 = pencil.diff(u), pencil.diff(v)
        ell = sp.Matrix([[1, 2]])
        # Y has equation 2 p0 + 3 p1 - p2 + ell(z) = 0.
        first = -(3*h - k + (ell*r1*z)[0])
        second = 2*h + 3*k + (ell*r0*z)[0]
        rh = pencil.xreplace({u:h, v:k})
        rdir = pencil.xreplace({u:first, v:second})
        f = sp.Matrix.vstack(sp.Matrix([first*h, first*k+second*h, second*k]), rdir*z)
        deck = sp.Matrix.vstack(rh.det()*sp.Matrix([first, second]), rh.adjugate()*rdir*z)
        assert sp.expand(f[1]**2 - 4*f[0]*f[2] - (first*k-second*h)**2) == 0
        # Exact projective identities via rational functions on the input.
        substitution = dict(zip(point, deck))
        for vec in (f, point):
            moved = f.xreplace(substitution) if vec is f else deck.xreplace(substitution)
            assert all(sp.expand(vec[0]*moved[i] - moved[0]*vec[i]) == 0 for i in range(1,len(vec)))
        assert sp.expand(h*deck[1]-k*deck[0]) != 0


if __name__ == "__main__":
    verify_discriminants()
    verify_deck()
    print("PASS: seven discriminant systems, transverse branch, three double-cover deck models")
