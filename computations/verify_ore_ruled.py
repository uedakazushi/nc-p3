"""Exact pullback, change of frame and incident representatives on the cone."""
from itertools import combinations

import sympy as sp

from ore_ruled import (base, bracket, coords, incident, linear_directions, point,
                       quadratics, quotient, recover, t, u, x, y)


def outer(v,w):
    return v*w.T-w*v.T


def check_model(kind):
    N,F = quotient(kind)
    C = sp.Matrix(2,2,sp.symbols("c:4"))
    q = sp.Matrix(sp.symbols("q:3"))
    B = bracket(kind,C,q)
    assert recover(kind,B)==(C,q)
    for j in range(4):
        assert sp.expand(sum(B[i,j].diff(coords[i]) for i in range(4)))==0
    for i,j,k in combinations(range(4),3):
        assert sp.expand(N[i]*B[j,k]-N[j]*B[i,k]+N[k]*B[i,j])==0
        jac = sum(B[m,l]*B[n,o].diff(coords[l])
                  for l in range(4) for m,n,o in ((i,j,k),(j,k,i),(k,i,j)))
        assert sp.expand(jac)==0
    a,b,c,d,k,l,m,n,r = sp.symbols("a b c d k l m n rho")
    P = sp.Matrix([[a,b],[c,d]])
    if kind=="22":
        G = P.row_join(sp.zeros(2)).col_join(sp.Matrix([[k,l],[m,n]]).row_join(r*P))
        beta = r*P.det()
        Q = a*t*(m*t+n*u) + b*u*(m*t+n*u) - (c*t+d*u)*(k*t+l*u)
    else:
        P[0,1] = 0
        G = sp.Matrix([[a,0,0,0],[c,d,0,0],[k,0,r*a,0],[m,n,r*k,r**2*a]])
        beta = r**2*a**2
        Q = (2*a*m-k**2)*t**2+2*a*n*t*u
    mapping = dict(zip(coords,G*point))
    assert sp.expand(G.det()-r*P.det()*beta)==0
    assert (G*N-r*N.xreplace(mapping)).applyfunc(sp.expand).is_zero_matrix
    assert sp.expand(F.xreplace(mapping)-beta*F-Q)==0
    # Evaluate the pushed field on the new base and on F' in the old variables.
    a0,a1 = r*P*C*base
    delta = r*(beta*(-C.trace()*F+q.dot(quadratics))
               +sp.Matrix((Q.diff(t),Q.diff(u))).dot(C*base))
    L = [F.diff(z).xreplace(mapping) for z in coords]
    check = sp.zeros(4)
    check[0,2],check[0,3],check[1,2],check[1,3] = -a0*L[3],a0*L[2],-a1*L[3],a1*L[2]
    check[2,3] = delta-a0*L[0]-a1*L[1]
    assert (G*B*G.T-check+check.T).applyfunc(sp.expand)==sp.zeros(4)
    print(kind, "invariants, normalizer, determinant, contraction, Jacobi and inverse checked.")


def check_incidence():
    for ep,delta,name in [(0,0,"Bsing"),(0,1,"B4"),(1,0,"B3+1")]:
        C,q = [[1,-ep],[0,-1]],[0,0,2*delta]
        B = bracket("31",C,q)
        values = [0,u*t,u*x,-t**2+ep*t*u,-t*x+ep*u*x,-t*y+ep*u*y+delta*u**2]
        assert [B[i,j]/2 for i,j in combinations([1,0,2,3],2)]==values
        assert incident("31",C,q)==name and len(linear_directions(B))==1
    for kind,ordered,q,name in [
            ("22",(-5,3,-1,7),0,"E13"),("31",(-5,7,-1,3),0,"E12"),
            ("31",(-1,-5,3,7),sp.Rational(70,3),"E23")]:
        N,F = quotient(kind)
        C = sp.diag(*ordered[:2])
        E = outer(sp.diag(*ordered)*point,N)
        if name=="E23":
            E[2,3] -= 35*t**2/3
            E[3,2] += 35*t**2/3
        B = bracket(kind,C,[q,0,0])
        assert (B+F.diff(t,y)*E).applyfunc(sp.expand)==sp.zeros(4)
        assert incident(kind,C,[q,0,0])==name and len(linear_directions(B))==1
    for kind,C,q in [("22",[[1,0],[0,-1]],[0,1,0]),("31",[[1,0],[1,-3]],[1,2,0])]:
        assert len(linear_directions(bracket(kind,C,q)))>=2
        assert incident(kind,C,q)=="L"
    print("Three pure-square and three exceptional representatives, and both logarithmic types checked.")


if __name__=="__main__":
    for name in ("22","31"):
        check_model(name)
    check_incidence()
