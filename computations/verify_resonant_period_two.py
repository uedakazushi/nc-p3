#!/usr/bin/env python3
"""Exact four-slot maps and equivariant root coordinates on the mixed middle stratum.
Work over Q[a]/(a^4+1), with q=C*Y/2; no numeric specializations.
"""
import json
from collections import defaultdict
import sympy as sp

a,p,q,C,Y,theta=sp.symbols('a p q C Y theta')
mod=a**4+1

def red(v):
    n,d=sp.fraction(sp.cancel(v))
    return sp.rem(sp.expand(n*sp.invert(d,mod,a)),mod,a)

def clean(v):return {w:z for w,c in v.items() if (z:=red(c))!=0}
def add(*terms):
    ans=defaultdict(lambda:sp.Integer(0))
    for scale,tensor in terms:
        for w,c in tensor.items():ans[w]+=scale*c
    return clean(ans)
def cyclic(w):
    ans=defaultdict(lambda:sp.Integer(0))
    for j in range(4):
        ans[w]+=(-1)**j;w=w[1:]+w[:1]
    return clean(ans)
def background():
    return add((-1,cyclic((0,1,2,3))),(1/a,cyclic((0,1,3,2))),
               (1/a**2,cyclic((0,2,1,3))),(-1/a,cyclic((0,2,3,1))),
               (-1,cyclic((0,3,1,2))),(1/a**2,cyclic((0,3,2,1))))
R=add((-1,cyclic((1,3,2,3))))
S=add((-a**2,cyclic((1,2,3,3))),(-1,cyclic((1,3,3,2))))
F=add((-1,cyclic((0,3,3,3))))
G={(1,2,1,2):a**2,(2,1,2,1):a**2}
D={(1,2,3,3):2*a**2,(1,3,2,3):-2*a,(1,3,3,2):1,
   (2,1,3,3):-1,(3,1,2,3):a**2,(3,3,1,2):a**2}
def tensor(pv,qv,cv,yv):
    return add((1,background()),(pv,R),(qv,S),(cv,F),(yv,G),(cv*yv,D),
               (a**2*(2*cv**2*yv-2*cv*qv),{(3,3,3,3):1}))
def rho(t):return clean({w[1:]+w[:1]:-c for w,c in t.items()})
def invol(t):
    ans={}
    for w,c in t.items():
        z=tuple({1:2,2:1}.get(j,j) for j in w)
        power=sum(2*i*(1 if j==2 else -1 if j==1 else 0) for i,j in enumerate(w))
        ans[z]=c*a**power
    return clean(ans)
def gauge(t,coeffs):
    ans=defaultdict(lambda:sp.Integer(0))
    for w,c in t.items():
        terms={w:c}
        for i,k in enumerate(coeffs):
            extra={}
            for z,v in terms.items():
                if z[i]==0:
                    zz=z[:i]+(3,)+z[i+1:];extra[zz]=extra.get(zz,0)+k*v
            for z,v in extra.items():terms[z]=terms.get(z,0)+v
        for z,v in terms.items():ans[z]+=v
    return clean(ans)
def diagonal(t,diag):
    return clean({w:c*sp.prod(diag[j] for j in w)/sp.prod(diag) for w,c in t.items()})
def difference(t,v):return add((1,t),(-1,v))

def main():
    T=tensor(p,C*Y/2,C,Y)
    tr=tensor(p+a*C*Y,-C*Y/2,C,-Y)
    ts=tensor(-p,-C*Y/2,C,-Y)
    assert not difference(rho(T),gauge(tr,[-a**2*C*Y,-a**2*C*Y,0,0]))
    assert not difference(invol(T),gauge(ts,[-2*a**2*C*Y,-2*a**2*C*Y,-2*a**2*C*Y,0]))
    assert not difference(invol(invol(T)),T)
    assert not difference(diagonal(T,[C*Y,C,1,1]),tensor(p/(C*Y),sp.Rational(1,2),1,1))
    assert not difference(rho(rho(T)),gauge(T,[0,a**2*C*Y,0,-a**2*C*Y]))
    corrected_p=p+a*C*Y/2
    assert sp.expand((p+a*C*Y)+a*C*(-Y)/2-corrected_p)==0
    assert sp.expand(-p+a*C*(-Y)/2+corrected_p)==0
    # theta-zero source: common u -> -u matches rho after the exact unipotent gauge.
    T0=tensor(-a*C*Y/2,C*Y/2,C,Y)
    hT0=diagonal(T0,[-1,1,1,1])
    assert not difference(rho(T0),gauge(hT0,[-a**2*C*Y,-a**2*C*Y,0,0]))
    # Exact normal form C=Y=1, p=theta-a/2, q=1/2.
    family=tensor(theta-a/2,sp.Rational(1,2),1,1)
    assert sp.expand((theta-a/2)+a/2-theta)==0
    opposite=tensor(-theta-a/2,sp.Rational(1,2),1,1)
    assert not difference(rho(family),gauge(diagonal(opposite,[-1,1,1,1]),[-a**2,-a**2,0,0]))
    print(json.dumps({'field':'Q[a]/(a^4+1)','tested_stratum':'X=Z=0,CY!=0,q=CY/2',
       'tensor_words':len(family),'rho_gauge':'I-a^2*C*Y*E_tu in slots 0,1',
       's_gauge':'I-2*a^2*C*Y*E_tu in slots 0,1,2',
       'corrected_root':'p_tilde=p+a*C*Y/2','normal_form':'C=Y=1,q=1/2,p=theta-a/2',
       'assertions':'PASS: rho, s, involutivity, diagonal normalization, two-shift unipotent gauge, theta-zero one-shift, theta->minus-theta shift'},indent=2))
if __name__=='__main__':main()
