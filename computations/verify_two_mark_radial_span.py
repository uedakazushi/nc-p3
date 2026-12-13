"""All finite scalings and the limiting coefficient space at infinity."""
import numpy as np
import sympy as sp
from verify_two_mark_radial import (E,W,p,w,x,flags,coefficients,
                                   minor_gcd,exception)


def verify(H):
    a,b = sp.symbols('a b')
    U = sp.eye(2)+a*sp.Matrix(E.tolist())
    R = (sp.eye(2)+b*sp.Matrix(W.tolist()))*sp.Matrix(flags.R.tolist())
    V = U.adjugate()*sp.Matrix(W.tolist())*R
    form = sp.Poly(V[0,1]-V[1,0],a,b,modulus=p)
    assert form==sp.Poly(a*b-31*a+40*b-6,a,b,modulus=p)
    assert (-6+31*40)%p and w.mat(H[0]).rank()==4
    assert minor_gcd(H,13,True)==sp.Poly(x**9,x,modulus=p)*exception**5

    assert w.mat(H[4]).rank()==8
    rev = minor_gcd(H[::-1],13,True)
    assert rev.as_dict().keys() and min(k[0] for k in rev.as_dict())==5
    print("PASS: ranks 4 and 8, finite gcd z^9 D^5, order 5 at infinity.")


if __name__=='__main__':
    verify(coefficients())
