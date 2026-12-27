"""Rank-two additive quotients in the commutative fiber of the quadric cone component QC = L(1,1,2).

Use the standard coordinates of thm:ore-ruled, in the order t,u,x,y.
The columns of q are the coefficients of t²,tu,u². Matrices describe
fields on point coordinates. All symbolic identities are in characteristic zero.
"""
from itertools import combinations

import sympy as sp

t,u,x,y = coords = sp.symbols("t u x y")
point = sp.Matrix(coords)
base = sp.Matrix((t,u))
quadratics = (t**2,t*u,u**2)


def _sizes(kind,C,q):
    if kind not in ("22","31"):
        raise ValueError("expected Jordan type 22 or 31")
    C,q = sp.Matrix(C),sp.Matrix(q)
    if C.shape!=(2,2) or q.shape!=(3,1):
        raise ValueError("expected a 2 by 2 matrix and a column of length three")
    if any(z.has(sp.Float) for z in list(C)+list(q)):
        raise ValueError("use exact coefficients")
    return C,q


def quotient(kind):
    if kind=="22":
        return sp.Matrix((0,0,t,u)),t*y-u*x
    if kind=="31":
        return sp.Matrix((0,0,t,x)),2*t*y-x**2
    raise ValueError("unknown nilpotent")


def bracket(kind,C,q):
    """Pull back the contraction on the cone and dualize with dt du dx dy."""
    C,q = _sizes(kind,C,q)
    _,F = quotient(kind)
    a,b = C*base
    h = -C.trace()*F+q.dot(quadratics)-a*F.diff(t)-b*F.diff(u)
    B = sp.zeros(4)
    B[0,2],B[0,3] = -a*F.diff(y),a*F.diff(x)
    B[1,2],B[1,3] = -b*F.diff(y),b*F.diff(x)
    B[2,3] = h
    return (B-B.T).applyfunc(sp.expand)


def recover(kind,B):
    """Read the field in an adapted frame and check the entire input."""
    _,F = quotient(kind)
    B = sp.Matrix(B)
    if B.shape!=(4,4) or any(z.has(sp.Float) for z in B):
        raise ValueError("expected an exact 4 by 4 skew matrix")
    rows = [sp.Poly(B[i,2],*coords) for i in range(2)]
    C = sp.Matrix([[-row.coeff_monomial(m) for m in (t**2,t*u)]
                   for row in rows]) / F.diff(t,y)
    tail = sp.Poly(B[2,3],*coords)
    q = sp.Matrix([tail.coeff_monomial(m) for m in quadratics])
    if (bracket(kind,C,q)-B).applyfunc(sp.expand)!=sp.zeros(4):
        raise ValueError("not in this frame")
    return C,q


def linear_directions(B):
    """Basis of traceless linear fields whose wedge with B vanishes."""
    Z = sp.Matrix(4,4,sp.symbols("z:16"))
    v = Z*point
    constraints = [Z.trace()]
    for i,j,k in combinations(range(4),3):
        polynomial = sp.Poly(v[i]*B[j,k]-v[j]*B[i,k]+v[k]*B[i,j],*coords)
        constraints.extend(polynomial.coeffs())
    A,b = sp.linear_eq_to_matrix(constraints,list(Z))
    assert b.is_zero_matrix
    return [sp.Matrix(4,4,col) for col in A.nullspace()]


def incident(kind,C,q):
    """Return the additional type for exact rational, noncentral data."""
    C,q = _sizes(kind,C,q)
    if any(z.is_Rational is not True for z in list(C)+list(q)) or not C.det():
        raise ValueError("use rational coefficients with det C nonzero")
    a,b,c,d = C
    if kind=="22":
        if not C.trace():
            return "L"
        if 15*C.trace()**2+4*C.det()==0:
            return "E13"
        return None
    if b==0 and q[2]==0:
        if d==-3*a:
            return "L"
        if 7*a+5*d==0:
            return "E12"
        if d==5*a:
            return "E23"
    if C.trace()==0:
        A = sp.Matrix([[2*a,c,0],[2*b,0,2*c],[0,b,2*d]])
        if A.rank()==A.row_join(q).rank():
            if b:
                return "B3+1"
            return "B4" if q[2] else "Bsing"
    return None
