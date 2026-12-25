"""Jet elimination and the elliptic difference of gluing line bundles."""
import sympy as sp

l, u, k, n, a, t, w = sp.symbols("l u k n a t kappa")
U = k*l*(1-u**2)+(l**2-1)*u*n
V = (l+u)*k*(k-n)-(l-u)*(l-1/l)


def jets():
    """Use a polynomial variable z after multiplying by the pole order."""
    z = sp.Symbol("z")
    r = 1-k*z+(a/2+l)*z**2-l*k*z**3
    s = 1-n*z+(a/2+u)*z**2-u*n*z**3
    b = 2*k*w/(w-1)
    # z^4 I and z^2 J. Extract coefficients from polynomials only.
    f = ((r*r-1+b*r*z)*(z+t*s)**2
         -(z*z/l-l*r*r*z*z+b*r*z)*(u*s+t*z)**2/u)
    d = l*r*r-u*s*s
    p = sp.Poly(f, z, domain="EX")
    assert sp.cancel(p.nth(0)) == 0
    jet = [sp.factor(sp.cancel(p.nth(i)).subs({t**2: w*u, a: k*k-l-1/l})) for i in (1, 2, 3)]
    j = [sp.expand(d).coeff(z, i) for i in (0, 1)]
    assert jet[0] == 0
    assert sp.cancel(jet[2]*j[0]-jet[1]*j[1]+2*((1+w)*U+2*t*V)) == 0
    return jet, j


def addition():
    x = ((k*l+n*u)/(l-u))**2-a-l-u
    diff = (U*U-l*u*x*V*V).subs(a, k*k-l-1/l)
    numerator = sp.fraction(sp.cancel(diff))[0]
    return sp.rem(numerator, n*n-(u+k*k-l-1/l+1/u), n).cancel()


def point_check():
    from septic_two_torelli import ELL, M, P, add, inv, neg
    x, y = ELL
    m, v = M
    slope = -y*inv(x) % P
    lam = (16-slope) % P
    values = {k: slope, l: x, u: m, n: -v*inv(m) % P}
    kappa = (lam+slope)*inv(lam-slope) % P
    s = int(sp.cancel(U.subs(values)))
    num, den = sp.fraction(sp.cancel(V.subs(values)))
    g = int(num)*inv(int(den)) % P
    assert ((1+kappa)*s+2*10*g) % P == 0
    assert (10**2-kappa*m) % P == 0
    point = add(M, neg(ELL))
    assert point[0] == (lam**2-slope**2)*inv(x*lam**2) % P
    return point


if __name__ == "__main__":
    print("pole coefficients", jets())
    print("difference identity", addition())
    print("gluing class over F101", point_check())
