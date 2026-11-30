"""Check shared-center profiles, the stationary divisor and residual pencil arithmetic."""
from itertools import product
import sympy as sp

M,a1,a2,c,j,k,l,one,two = [sp.eye(9).col(i) for i in range(9)]
metric = sp.diag(1,*[-1]*8)


def pair(x,y):
    return (x.T*metric*y)[0]


P=4*M-2*a1-2*a2-c-j-k-l
HY=P+M-c
A=M-a1-a2
L=M-a1-c-j
for shared in (False,True):
    C=M-a2-j-k if shared else M-a2-k-l
    extra=j-l if shared else 0*M
    assert P-M == A+L+C+extra
    assert [pair(HY,x) for x in (A,L,C,extra)]==[1,0,1,0]
    assert pair(L,C)==int(not shared)
    assert pair(M-a2-c,C)==0
    assert pair(A,C)==0
profiles={(s,v,4-s-v) for s,v in product(range(1,4),range(5))
          if s+v<=4 and 2*s+v-4==0}
assert profiles=={(1,2,1),(2,0,2)}
print("PASS: both reduced tangent divisors, stationary branch degrees and integral pencil profiles")
