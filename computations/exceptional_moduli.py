"""Exceptional plane sections, the pointed genus-one curve and its stable genus-two image.

The elementary coefficient operations accept SymPy expressions. Construction of
a class takes exact algebraic input, with isomorphism over the complex numbers.
Conventions are those of sections/exceptional_curves.tex and exceptional_moduli.tex.
"""
from math import comb
import sympy as sp


a, b, c = sp.symbols('a b c')  # dual plane
s, x, y, t = sp.symbols('s x y t')


def elliptic_cubic(A, B):
    return s**3-6*B*s-2*A


def planar_field(A, B):
    """Affine field after slicing z=A*t/3+B*x and putting t=1."""
    return A+3*B*x-x*y, A*x+2*B*y+2*B*x**2-2*y**2


def quartic(A, B):
    f = (2*B*c**2-b**2)*x**2+(A*c**2+B*b*c-3*a*b)*x+A*b*c-2*B*a*c-2*a**2
    return sp.discriminant(f, x)


def branch_sextic(A, B):
    return c*(b**2-2*B*c**2)*(A*b**3-12*B**2*b**2*c+6*A*B*b*c**2+
                              (8*B**3-2*A**2)*c**3)


def transvectant(g, h, m):
    """Unnormalized binary transvectant in b,c."""
    return sp.expand(sum((-1)**i*comb(m,i)*sp.diff(g,b,m-i,c,i)*sp.diff(h,b,i,c,m-i)
                         for i in range(m+1)))


def invariants(f):
    I = transvectant(f,f,6)
    M = transvectant(f,f,4)
    J = transvectant(M,M,4)
    R = transvectant(M,transvectant(M,M,2),4)
    return I, J, R


def stable_j(f):
    """Inverse on the image of the exceptional family, including stable limits.

    This function evaluates invariants and presupposes membership. It is not
    a recognition test for arbitrary binary sextics.
    """
    f = sp.sympify(f)
    if f.has(sp.Float) or f.free_symbols - {b,c}:
        raise ValueError('Use an exact sextic in b,c')
    F = sp.Poly(f,b,c)
    if not F.is_homogeneous or F.total_degree()!=6:
        raise ValueError('Expected a binary sextic')
    if sp.gcd(sp.gcd(f,f.diff(b)), f.diff(c)).as_poly(b,c).total_degree() > 2:
        raise ValueError('A triple root or three double roots is not allowed')
    repeated = sp.gcd(f.diff(b),f.diff(c))
    if sp.Poly(sp.gcd(repeated.diff(b),repeated.diff(c)),b,c).total_degree()>0:
        raise ValueError('Sextic is not stable')
    I, J, R = invariants(f)
    if I == 0:
        if J != 0 or R == 0:
            raise ValueError('Unexpected invariants')
        return sp.S.Zero
    u = sp.cancel((344-sp.Rational(400,9)*J/I**2)/15)
    return sp.oo if u == 8 else sp.cancel(1728*8/(8-u))


def exceptional_pair(A, B):
    """Return elliptic j, genus of the normalized quartic and stable sextic."""
    A, B = map(sp.sympify, (A,B))
    if any(v.has(sp.Float) or v.is_algebraic is not True for v in (A,B)) or (A == B == 0):
        raise ValueError('Expected two exact algebraic parameters not both zero')
    delta = sp.simplify(A**2-8*B**3)
    if delta == 0:
        return sp.oo, 0, b**2*c**2*(b**2+3*c**2)
    return sp.cancel(-1728*8*B**3/delta), (1 if A*B == 0 else 2), branch_sextic(A,B)
