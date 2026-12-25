"""Twelve pencils of septic completions of a fixed five-section.

An exact integer specialization tests the ramification and the two invariants
of the elliptic curves. Ordered coordinates in W are r^2,s^2,rs,rh,sh.
"""
import sympy as sp
from flint import nmod_mat

T, W, Z = sp.symbols("t w z")
K, L, M = 2, 3, 5  # h^2 = k rs + l r^2 + m s^2
C, D = 2, 3
A_R = sp.Matrix([1, 3, 0, 0, C])
A_S = sp.Matrix([2, -1, 3, -2, 5])
A_H = sp.Matrix([-1, 1, 3, 4, -2])
B_R = sp.Matrix([1, -2, 4, 3, 1])
B_S = sp.Matrix([2, -3, 0, D, 0])
B_H = sp.Matrix([2, 1, -2, 3, -3])
CONSTANT = sp.Matrix([3, 1, Z, -1, 3])


def correction(t=T, w=W):
    """The five coefficients of the equation for 4xy after the two shifts."""
    h = D**2/t**2-C**2*t**2
    square = sp.Matrix([(D*w/t)**2+L*h, -C**2*w**2+M*h,
                        K*h, 2*D**2*w/t**2, -2*C**2*w*t])
    return CONSTANT+2*D/t*(B_R*w+B_H)-2*C*(A_S*w+A_H*t)+square


def projection():
    d = correction()
    first = (T**2*(d[3]-T*d[4])).expand()
    second = (T**2*(d[2]-W*d[4])).expand()
    p, q = first.coeff(W), first.coeff(W, 0)
    if (p*W+q-first).expand():
        raise ArithmeticError("the first equation must be linear")
    f = sp.cancel(p**2*second.subs(W, -q/p)).expand()
    if f.coeff(Z) != ((T*p)**2).expand():
        raise ArithmeticError("wrong coefficient of the moving parameter")
    return p, q, f


def ramification():
    p, q, f = projection()
    n = f.subs(Z, 0)
    den = f.coeff(Z)
    branch = sp.Poly(sp.discriminant(f, T), Z)
    return (sp.degree(p, T), sp.degree(sp.gcd(p, q), T),
            sp.degree(sp.gcd(n, den), T), sp.degree(sp.gcd(p, p.diff(T)), T),
            sp.degree(n, T), sp.degree(den, T), branch.degree(),
            branch.sqf_part().degree())


def elliptic_test(prime=1009):
    """All twelve j values in the etale algebra of the fibre Z=0."""
    if not sp.isprime(prime) or prime <= 3:
        raise ValueError("use a prime greater than 3")
    p, q, f = projection()
    n = sp.Poly(f.subs(Z, 0), T, modulus=prime)
    if n.degree() != 12 or n.sqf_part().degree() != 12:
        raise ValueError("bad reduction of the fibre")

    def red(x):
        a, b = sp.fraction(sp.cancel(x))
        a, b = (sp.Poly(y, T, modulus=prime) for y in (a, b))
        return (a*b.invert(n)).rem(n)

    e = red(D/T)
    ar, f0, g0, bs = A_R[0], A_R[1], B_S[0], B_S[1]
    dvec = [red(y.subs({W: -q/p, Z: 0})) for y in correction()]
    r, s, h = dvec[0], dvec[1], dvec[4]
    if (dvec[3]-red(T)*h).rem(n) or (dvec[2]-red(-q/p)*h).rem(n):
        raise ArithmeticError("the two uneliminated equations do not hold")
    # Shift u by -ar*r and v by -bs*s before taking the two binary determinants.
    dr, ds = r-2*bs*g0+ar**2, s-bs**2+2*ar*f0
    g = h-2*bs*e+2*ar*C
    u0, u1, u2 = -e**2, 2*e*g-4*C**2*g0, 4*C**2*dr-g**2
    v0, v1, v2 = red(-C**2), -4*C*e*f0, 4*C*(g*f0-C*ds)
    a, b, c, d, e4 = [y.rem(n) for y in
                      (u0*v0, u0*v1+u1*v0, u0*v2+u1*v1+u2*v0,
                       u2*v1+u1*v2, u2*v2)]
    inv2 = (12*a*e4-3*b*d+c**2).rem(n)
    inv3 = (72*a*c*e4+9*b*c*d-27*a*d**2-27*b**2*e4-2*c**3).rem(n)
    disc = (4*inv2**3-inv3**2).rem(n)
    j = (6912*inv2**3*disc.invert(n)).rem(n)
    powers = [(j**i).rem(n) for i in range(12)]
    rank = nmod_mat([[int(x.nth(i)) for i in range(12)] for x in powers], prime).rank()
    exclusions = red((L-M*T**2)*(q**2-2*K*T*p**2))
    return n.sqf_part().degree(), disc.gcd(n).degree(), exclusions.gcd(n).degree(), rank


if __name__ == "__main__":
    print("poles and branches", ramification())
    print("length, bad curves, exceptions, rank of j", elliptic_test())
