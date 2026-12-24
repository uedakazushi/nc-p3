"""Exact identities on the tangent planes, compactifications and boundary."""
from fractions import Fraction as F

import sympy as sp

from negative_clusters import cluster, quotient, recover


def check_edges():
    u = sp.Symbol("u")
    for i in (-1,1):
        # The common contact point has u=1/(normalization parameter).
        y1 = u/(1+u*(1-i)/2)
        w1 = i*u*y1
        y4 = -u/(1+(1-i)*u)
        w4 = -i*y4**2
        for change in (y1-w1/4-u+u**2/2-i*u**2/4, w1-i*u**2,
                       y4+u+i*u**2-u**2, w4+i*u**2):
            assert sp.series(change,u,0,3).removeO()==0
    r,s,t,h = sp.symbols("r s t h")
    equations = [r*s+16*h,(t+F(1,8))*r-(t-F(1,8))*s]
    for offset in [-1,1]:
        resultant = sp.resultant(*(e.subs(s,r+offset) for e in equations),r)
        assert sp.expand(resultant-h-t**2+F(1,64))==0
    k = s/r
    assert sp.cancel(4*r*s/(4*k/(k-1)**2)-(s-r)**2)==0
    count=0
    for v in range(-8,9):
        for b in range(-8,9):
            if v*v-1==-b:
                continue
            t0,h0 = F(v,8),F(b,64)
            z = cluster(t0,h0)
            assert recover(z.k,z.l)==(t0,h0)
            a = quotient(z.k,z.l)
            other = cluster(-t0,h0)
            assert quotient(other.k,other.l)==a
            assert a.period==(1 if v==0 else 2)
            assert (2*a.sigma-2)/a.u==v*v-1 and (2*a.sigma+2)/a.u==-b
            count+=1
    print(count,"ordered clusters recovered.")


def check_surfaces():
    # Intersection on P1 x P1 blown up at n points.
    for n in (4,2):
        pair = sp.diag(sp.Matrix([[0,1],[1,0]]),-sp.eye(n))
        def product(a,b):
            return (a.T*pair*b)[0]
        v = [sp.eye(n+2).col(i) for i in range(n+2)]
        x,y,*e = v
        antican = 2*(x+y)-sum(e,sp.zeros(n+2,1))
        assert product(antican,antican)==8-n
        if n==4:
            sides = [x-e[0]-e[1],x-e[2]-e[3],y-e[0]-e[2],y-e[1]-e[3]]
            assert all(product(a,b)==(-2 if a==b else 0)
                       for a in sides for b in sides)
            assert all(product(a,antican)==0 for a in sides)
        else:
            assert x+(y-e[1])+(x+y-e[0])==antican
            assert product(x-e[0]-e[1],x-e[0]-e[1])==-2
            assert product(y-e[0],y-e[0])==-1
    print("Intersection forms and anticanonical boundary checked.")


def check_limits():
    u,s,l = sp.symbols("u sigma lambda")
    d2 = u/4
    l2 = (s-1)/2+d2
    a = l2/d2-1
    v = -(d2-1-l2)/d2
    assert sp.cancel((a-v)*u+4)==0
    assert sp.cancel((a+v)+s*(a-v))==0
    b,c,B,C,L = sp.symbols("b c B C L")
    z,w,Z,W = 2*b+L*c,-2*b+L*c,2*B+L*C,-2*B+L*C
    assert sp.expand(z*W+w*Z+8*b*B-2*L**2*c*C)==0
    assert sp.expand(z*W-w*Z-4*L*(b*C-c*B))==0
    m2 = (1+l*l)/(l*l)
    ell = sp.cancel((1+m2)/(1-m2))
    assert sp.cancel(ell.subs(l**2,l2.subs(u,0))+s)==0
    print("The persistent torus moves the vertices with value -sigma.")


if __name__ == "__main__":
    check_edges()
    check_surfaces()
    check_limits()
