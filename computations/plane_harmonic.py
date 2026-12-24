"""Recover harmonic incidence from an unordered reduced planar eigenscheme.

The input for identify is seven rational projective points in any frame.
The reconstruction and the elliptic invariant also accept exact algebraic
numbers.  Reference: thm:plane-harmonic through cor:plane-harmonic-cremona.
"""
from itertools import combinations
from typing import NamedTuple

import sympy as sp


class EllipticParameters(NamedTuple):
    lam: object
    h: object
    j: object


def _exact(z):
    a = sp.simplify(sp.sympify(z))
    if a.has(sp.Float) or a.is_algebraic is not True:
        raise ValueError("expected exact algebraic data")
    return a


def _pair(alpha,beta):
    a,b = map(_exact,(alpha,beta))
    if (a-1).equals(0) or (b-1).equals(0):
        raise ValueError("the two values must be different from one")
    return a,b


def harmonic_points(r,s):
    """Seven column vectors, with the last two on the axis."""
    r,s = map(_exact,(r,s))
    if sp.simplify(r*s*(r-s)*(r*s-1)).equals(0):
        raise ValueError("collision or six points on a conic")
    return [sp.Matrix(v) for v in [(0,0,1),(1,0,1),(1,0,-1),(0,1,1),
                                    (0,1,-1),(1,r,0),(1,s,0)]]


def parameters(r,s):
    """The ordered invariants of the two axis coordinates."""
    r,s = (v[1] for v in harmonic_points(r,s)[-2:])
    return tuple(map(sp.simplify,((r*s+1)**2/(4*r*s),(r+s)**2/(4*r*s))))


def reconstruct(alpha,beta):
    a,b = _pair(alpha,beta)
    u,v = (2*c-1+2*sp.sqrt(c*(c-1)) for c in (a,b))
    r = sp.sqrt(sp.expand(u*v))
    return harmonic_points(r,sp.simplify(u/r))


def elliptic(alpha,beta):
    a,b = _pair(alpha,beta)
    if (a-b).equals(0):
        return None
    lam = sp.simplify((b-1)/(a-1))
    j = 16*(1+14*lam+lam**2)**3/(lam*(1-lam)**4)
    return EllipticParameters(lam,sp.simplify(1/(1-a)),sp.simplify(j))


def _midpoint(o,p,q):
    a,b = sp.Matrix.hstack(p,q).gauss_jordan_solve(o)[0]
    return a*p-b*q


def identify(points):
    """Return the ordered pair or None for a valid non-harmonic septet."""
    P = [sp.Matrix(v) for v in points]
    if len(P)!=7 or any(v.shape!=(3,1) or not all(x.is_Rational for x in v) for v in P):
        raise ValueError("use seven columns of three rational coordinates")
    rows = [[x*x,x*y,x*z,y*y,y*z,z*z] for x,y,z in P]
    if any(sp.Matrix(group).det()==0 for group in combinations(rows,6)):
        raise ValueError("invalid seven points or six lie on a conic")
    indices = set(range(7))
    answers = set()
    for i,o in enumerate(P):
        pairs = [(j,k) for j,k in combinations(sorted(indices-{i}),2)
                 if sp.Matrix.hstack(o,P[j],P[k]).det()==0]
        for (j,k),(l,m) in combinations(pairs,2):
            e = _midpoint(o,P[j],P[k])
            f = _midpoint(o,P[l],P[m])
            change = sp.Matrix.hstack(e,f,o).inv()
            v,w = (change*P[n] for n in sorted(indices-{i,j,k,l,m}))
            if v[2]==w[2]==0:
                answers.add(parameters(v[1]/v[0],w[1]/w[0]))
    if len(answers)>1:
        raise AssertionError("inconsistent axes")
    return next(iter(answers),None)
