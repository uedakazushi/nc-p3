"""Polynomial identities for the full nondegenerate four-generator Sklyanin family.

Clear denominators in QQ(a,b), c=-(a+b)/(1+ab).  No division by generic
pivots: every inverted scalar is checked to be a unit on the stated open.
"""
from itertools import combinations, product
import sympy as sp

a,b = sp.symbols('a b')
d = 1+a*b
c = -(a+b)/d
abc = (None, a,b,c)
cycles = [(1,2,3),(2,3,1),(3,1,2)]
units = [a,b,a+b,d,1-a,1+a,1-b,1+b]
allowed = {sp.Poly(z,a,b).monic() for z in units}


def unit(z):
    z = sp.cancel(z)
    assert z != 0
    for q in sp.fraction(z):
        assert all(sp.Poly(f,a,b).monic() in allowed for f,_ in sp.factor_list(q)[1])


def zero(z):
    assert sp.cancel(z) == 0, z


def matrices(c):
    abc = (None,a,b,c)
    x = sp.symbols('x:4')
    I = sp.eye(4)
    rows = []
    for i,j,k in cycles:
        rows += [x[0]*I[i,:]-x[i]*I[0,:]-abc[i]*(x[j]*I[k,:]+x[k]*I[j,:]),
                 x[j]*I[k,:]-x[k]*I[j,:]-x[0]*I[i,:]-x[i]*I[0,:]]
    M = sp.Matrix.vstack(*rows)
    coeffs = [(1,1,1,1), (1,-b*c,-c,b), (1,c,-c*a,-a), (1,-b,a,-a*b)]
    Q = [sum(z*y**2 for z,y in zip(t,x)) for t in coeffs]
    for h,l in (combinations(range(4),2) if c.is_Symbol is False else ()):
        unit(coeffs[3][h]-coeffs[3][l])
        unit(coeffs[h][1]-coeffs[l][1])
    for t in ([] if c.is_Symbol else coeffs):
        for z in t:
            unit(z)
        for j in (2,3):
            zero((t[j]-1)*(-b-1)-(t[1]-1)*(coeffs[3][j]-1))
    for i,j,k in cycles:
        L = x[0]*x[i]
        H = x[j]*x[k]
        # The first pair is complete and the other two contribute one row each.
        for u,v,goal in [(0,0,(L+abc[i]*H)*Q[i]),(0,1,-(L+H)*Q[k]),
                         (1,0,-(L-H)*Q[j]),(1,1,(L-abc[i]*H)*Q[0])]:
            ix = [2*i-2,2*i-1,2*j-2+u,2*k-2+v]
            zero(M[ix,:].det(method='domain-ge')-2*goal)
        if c.is_Symbol:
            continue
        t = M[[2*i-2,2*i-1,2*j-2,2*j-1],:].det(method='domain-ge')
        # Solve Q0=Q3=0 in X0^2,X1^2, using only 1+b.
        r = ((abc[1]-1)*x[2]**2+(-a*b-1)*x[3]**2)/(b+1)
        zero(sp.expand(t).subs(x[0]**2,-r-x[2]**2-x[3]**2).subs(x[1]**2,r))
    if c.is_Symbol:
        zero(sp.Matrix([coeffs[i][:3] for i in (0,3,1)]).det()-a-b-c-a*b*c)
        print("PASS: 12 unrestricted identities and the cubic constraint")
        return
    print("PASS: 15 minors, diagonal pencil and all parameter denominators")


def top():
    p = [None,1,(1-a)/(1+b),(1+a)/(1-c)]
    l = [None,1,(1+a)/(1-b),(1-a)/(1+c)]
    w = {}
    for i,j,k in cycles:
        h = abc[i]
        for z in (h,1+h,1-h,p[i],l[i]):
            unit(z)
        zero((1+h)*p[i]-(1-abc[k])*p[k])
        zero((1+h)*l[i]-(1-abc[j])*l[j])
        zero(l[j]-l[k]-h*l[i])
        for word,value in [((0,i,0,i),p[i]), ((0,i,j,k),-(1+h)*p[i]/2),
                           ((0,i,k,j),(1-h)*p[i]/2), ((j,k,j,k),h*p[i])]:
            for _ in range(4):
                zero(w.get(word,value)-value)
                w[word] = value
                word, value = word[1:]+word[:1], -value
    for u,v in product(range(4),repeat=2):
        assert all((u,v,i,i) not in w for i in range(4))
        for i,j,k in cycles:
            A,B,C,D = [w.get((u,v,s,t),sp.S.Zero) for s,t in [(0,i),(i,0),(j,k),(k,j)]]
            zero(C+D+abc[i]*(A-B))
            zero(C-D+A+B)
    zero(sum(abc[i]*l[i] for i in range(1,4)))
    zero(sum(abc[i]*l[i]**2 for i in range(1,4)))
    print("PASS: signed cyclic tensor, all relation blocks and central coefficient identities")


if __name__ == '__main__':
    matrices(sp.Symbol("c"))
    matrices(c)
    top()
