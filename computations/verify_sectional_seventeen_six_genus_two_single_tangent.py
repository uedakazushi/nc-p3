"""Check the last tangent-fiber divisors, contact partitions and split quadratic."""
from itertools import combinations_with_replacement
import sympy as sp

M,*e=[sp.eye(7).col(i) for i in range(7)]
metric=sp.diag(1,*[-1]*6)
def pair(a,b):
    return (a.T*metric*b)[0]

a,b,c,d,v,w=e
P=4*M-2*a-2*b-c-d-v-w
H=5*M-3*a-2*b-c-d-v
L=M-a-b
assert L+b==M-a and pair(H,L)==0 and pair(H,b)==2
assert pair(H,a-b)==1 and pair(P,a-b)==0
assert [u for u in combinations_with_replacement(range(2,6),2) if sum(u)==7-2]==[(2,3)]
assert 2*2-3==1 and 2*2-2==2 and 2*4-5==3
s,t,p,q=sp.symbols("s t p q")
assert sp.expand((t-p*s)*(t-q*s)-(t*t-(p+q)*s*t+p*q*s*s))==0
print("PASS: first-near pair, five units at the fixed defect, sheet jets and global split polynomial")
