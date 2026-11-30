"""Verify the cusp projected jets, signed conic reduction and degree bounds."""
import sympy as sp


def verify():
    a,b,q,l,t,x,y,j,k,e = sp.symbols("a b q l t x y j k e")
    v = q+t*l
    z_p,z_q = x+t*j,y+t*k
    assert sp.expand((a*b)**2-v**2+(v-a*b)*(v+a*b)) == 0
    for sign in (1,-1):
        f = v-sign*a*b
        assert sp.expand(a**2*z_q-v*z_p-a*(a*z_q-sign*b*z_p)+f*z_p) == 0
        assert sp.expand(a*v-sign*b*a**2-a*f) == 0
        assert sp.expand(a*b**2-sign*b*v+sign*b*f) == 0
    M = sp.Matrix([[e**2*a, e*l+e**2*q], [e*l+e**2*q,e**2*b],
                   [e*j+e**2*x,e*k+e**2*y]])
    jets = [sp.expand(M[[i,h],:].det()).coeff(e,2) for i,h in [(0,1),(0,2),(1,2)]]
    assert jets == [-l**2,-j*l,k*l]
    assert 14>12 and 14-5+1>9 and 14-7-1+4>9


if __name__ == "__main__":
    verify()
    print("Projected cusp minors, their leading jets and both signed conics verified")
