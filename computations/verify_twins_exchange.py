"""Quadratic chord transformation and the branch locus of the exchange."""
from sympy import Poly, cancel, discriminant, expand, factor, symbols


def chord_residues():
    """Evaluate three quadrics on a pair at distance (0,0)."""
    x, s, n, y = symbols("x s n y")
    xp = x-s+n/x
    u, v, w = 2, x+n/x, x**2+(n/x)**2
    a, b = y*(1-n/x**2), y*(x-n**2/x**3)
    differences = (
        u*w-v**2-(xp**2+2*s*xp+s**2-4*n),
        a**2-v*w+s*v**2-n*u*v+4*n*xp,
        a*b-w**2+s*v*w-n*v**2-n*(s**2-4*n-xp**2),
    )
    return tuple(cancel(expand(r).subs(y**2, x**2*xp)) for r in differences)


def plane_residues():
    """Verify the plane transformation, pencil ratio and involution."""
    k, t, n, s = symbols("k t n s")
    r, m, v = t**2-s*t+n, t**2-n, 2*t-s
    l = m*k*(k-v)/(r*(t*k-r))
    d, u = s**2-4*n, (k-t+s)/n
    b0, b1, b2 = u*t-1, -k, -r
    a = -b1/(4*n)
    c = (b0-2*s*a-b2/n)/2
    h = (b0-2*s*a+b2/n)/(2*d)
    p = 4*(t-r/k)
    rp, mp, vp = v**2+2*s*v+d, v**2-d, 2*v+2*s
    z = r*(k-v)/(t*k-r)
    return tuple(cancel(b) for b in (
        c/a-v, v+2*s+d*h/a-p, v-rp/p-z,
        mp*p*(p-vp)*l+4*rp*(v*p-rp), k*z-l*r**2/m,
        r*(z-v)-k*(t*z-r),
    ))


def branch_polynomial():
    """Check the binary sextic discriminant; specialize n=1 by scaling."""
    x, t, s = symbols("x t s")
    r, m = t**2-s*t+1, t**2-1
    f = (m*(2*t-s)+x*r*t)**2-4*x*m*r**2
    # Binary sextic, leading coefficient allowed to vanish after specialization.
    assert Poly(f, t).degree() == 6
    g = (x**2+4)*(x**2-22*x-4)**2+16*s**2*(x-1)**5
    assert expand(discriminant(f, t)-4096*x**7*(s**2-4)**7*g) == 0
    return g


def level_curve():
    x, s = symbols("x s")
    g = branch_polynomial()
    assert expand(g-x*(x+4)**5-16*(s**2-4)*(x-1)**5) == 0
    return factor(discriminant(g, x))


if __name__ == "__main__":
    print("Quadrics:", chord_residues())
    print("Plane and dual pencil:", plane_residues())
    print("Branch polynomial discriminant:", level_curve())
