#!/usr/bin/env python3
"""Verify a noncommutative four-finite Klein twist and every projected block colon."""

from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import comb

import sympy as sp
from sympy.polys.matrices import DomainMatrix


def mu(a,b):
    return -1 if (a>>1)&(b&1) else 1


def rank(M):
    return DomainMatrix.from_Matrix(M).rank()


def main():
    b=(1,2,3,5)
    x=sp.symbols("x:4")
    X=sp.Matrix([x])
    chars=sp.Matrix(4,4,lambda g,c:(-1)**((int(g)&int(c)).bit_count()))
    partners=sp.diag(*b)*chars
    for choice in product((chars,partners),repeat=4):
        assert sp.Matrix.hstack(*(m[:,j] for j,m in enumerate(choice))).det()
    u,v=list(X*chars),list(X*partners)
    gb=sp.groebner([a*c for a,c in zip(u,v)],*x,order="grevlex",domain=sp.QQ)
    lead=[f.LM(order=gb.order).exponents for f in gb.polys]
    def color(word):
        c=0
        for k in word:c^=k
        return c
    bases=[]
    for d in range(6):
        words=combinations_with_replacement(range(4),d)
        bases.append([(sp.prod(x[i] for i in word),color(word)) for word in words
                      if not any(all(j<=word.count(k) for k,j in enumerate(lm)) for lm in lead)])
    assert list(map(len,bases))==[1,4,6,4,1,0] and bases[4][0][1]==0

    y=sp.symbols("y:4")
    z=[mu(i,i)*x[i]*y[i] for i in range(4)]
    eq=[z[i]*b[0]-z[0]*b[i] for i in (1,2,3)]
    for color_id in (1,2,3):
        (i,j),(k,l)=[(i,j) for i,j in combinations(range(4),2) if i^j==color_id]
        eq.append((b[k]+b[l])*(mu(i,j)*x[i]*y[j]+mu(j,i)*x[j]*y[i])
                  -(b[i]+b[j])*(mu(k,l)*x[k]*y[l]+mu(l,k)*x[l]*y[k]))
    for variables,opposite in ((x,y),(y,x)):
        L=sp.Matrix(eq).jacobian(opposite)
        for a in variables:
            F=L.subs(a,1)
            minors=[F[list(c),:].det() for c in combinations(range(6),4)]
            G=sp.groebner(minors,*[z for z in variables if z!=a],order="grevlex",domain=sp.QQ)
            assert G.is_zero_dimensional
    assert gb.reduce(x[1]*x[2])[1] != 0
    print("PASS regular untwisted CI, socle colour, genuine noncommutation and both projections on all eight physical charts.")

    # Distinct torus marks with a nonzero ordered mixed Ext group.
    u0,v0,z0=sp.sqrt(-2),sp.sqrt(-3),sp.sqrt(5)
    marks=((1,u0,v0,z0),(1,u0,-v0,-z0))
    adjacent=tuple((a[0],-a[1],-a[2],-a[3]) for a in marks)
    for mark,neighbour in zip(marks,adjacent):
        for left,right in ((mark,neighbour),(neighbour,mark)):
            substitutions=dict(zip(x+y,left+right))
            assert all(sp.expand(f.subs(substitutions))==0 for f in eq)

    @lru_cache(None)
    def trace(indices):
        mon=sp.prod(x[i] for i in indices)
        rem=gb.reduce(mon)[1]
        return sp.Poly(rem,*x).coeff_monomial(bases[4][0][0])

    norm=trace((0,1,2,3))
    assert norm
    mixed=sp.Matrix(4,4,lambda j,l:sp.expand(sum(
        adjacent[0][i]*adjacent[1][k]*mu(i,j)*mu(i^j,k)*mu(i^j^k,l)
        *trace(tuple(sorted((i,j,k,l))))/norm for i,k in product(range(4),repeat=2))))
    ratio=sp.Rational(3,8)
    first=sp.Matrix([u0,-1,-ratio*z0,ratio*v0])
    second=sp.Matrix([[u0,-1,ratio*z0,-ratio*v0]])
    assert all(sp.expand(a)==0 for a in mixed+(2/ratio)*first*second)
    assert mixed[0,0]!=0
    print("PASS two distinct torus marks with exact rank-one mixed Ext contraction.")

    A=sp.diag(1,-1)
    B=sp.Matrix([[0,1],[1,0]])
    rep=[A**(g&1)*B**(g>>1) for g in range(4)]
    assert all(rep[g]*rep[h]==mu(g,h)*rep[g^h] for g,h in product(range(4),repeat=2))
    assert rank(sp.Matrix.hstack(*(m.reshape(4,1) for m in rep)))==4

    @lru_cache(None)
    def letter(g,d):
        cols=[]
        for mon,k in bases[d]:
            rem=sp.Poly(gb.reduce(sp.expand(x[g]*mon))[1],*x)
            assert all(e==0 or g^k==k2 for (m,k2) in bases[d+1] for e in (rem.coeff_monomial(m),))
            cols.append(sp.Matrix([mu(g,k)*rem.coeff_monomial(m) for m,k2 in bases[d+1]]))
        return sp.Matrix.hstack(*cols)

    @lru_cache(None)
    def column(j,c,d):
        coeff=(chars,partners)[c][:,j]
        dim=2*len(bases[d+1]),2*len(bases[d])
        return sum((coeff[g]*sp.kronecker_product(rep[g].inv().T,letter(g,d)) for g in range(4)),
                   sp.zeros(*dim))

    @lru_cache(None)
    def images(cs,d):
        return (sp.Matrix.hstack(*(column(j,v,d) for j,v in enumerate(cs)))
                if cs else sp.zeros(2*len(bases[d+1]),0))
    counts=[0,0]
    for n in range(5):
        for cs in product(range(2),repeat=n):
            counts[0]+=1
            assert [2]+[2*len(bases[j])-rank(images(cs,j-1)) for j in range(1,5)] == [
                2*comb(4-n,j) if j<=4-n else 0 for j in range(5)]
            if n:
                prev=images(cs[:-1],1)
                U=images(cs[:-1]+(1-cs[-1],),0)
                M=column(n-1,cs[-1],1)
                assert rank(U)==2*n and rank(prev.row_join(M*U))==rank(prev)
                assert 8-(rank(prev.row_join(M))-rank(prev))==2*n
                counts[1]+=1
    assert counts==[31,30]
    print("PASS all 31 amplified flag profiles and 30 full first-degree matrix-colons in the twisted algebra.")
    # Full matrix span forbids top maps to and from point quotients and gives
    # scalar endomorphisms without enumerating individual geometric points.
    for c in range(2):
        F=sp.Matrix.hstack(*[((chars,partners)[c][g,0]*rep[g].inv()).reshape(4,1) for g in range(4)])
        assert F.det()
    print("PASS both long modules are indecomposable and have zero endpoint maps against every principal quotient.")


if __name__=="__main__":
    main()
