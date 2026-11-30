"""Check the two inverse plane profiles and the bicanonical cancellations."""
from itertools import combinations_with_replacement,permutations
import sympy as sp

M,*e=[sp.eye(7).col(i) for i in range(7)]
a,b,c,d,v,w=e
K=-3*M+sum(e,0*M)
P=4*M-2*a-2*b-c-d-v-w
L=M-a-b
f=M-a
R=2*M-sum(e,0*M)
metric=sp.diag(1,*[-1]*6)
def pair(x,y):
    return (x.T*metric*y)[0]

for sq,expected in [(8,(3,1,2,1,1,1)),(9,(3,2,1,1,1,0))]:
    profiles=set()
    for m in combinations_with_replacement(range(5),6):
        if sum(m)!=17-sq or sum(n*n for n in m)!=25-sq:
            continue
        for u in set(permutations(m)):
            if sum(u)+u[0]+u[1]==13:
                profiles.add(tuple(sorted(u[:2],reverse=True)+sorted(u[2:],reverse=True)))
    assert profiles==({expected,(2,2,2,2,1,0)} if sq==8 else {expected})
    B=5*M-sum((i*j for i,j in zip(expected,e)),0*M)
    assert (pair(B,B),pair(K,B),pair(B,P),pair(f,B))==(sq,2-sq,7,2)
    assert pair(B,L)==9-sq
    if sq==8:
        assert K+B==2*f-c
        assert P-2*a==4*f-2*b-c-d-v-w
        assert L+b==f
    else:
        assert B-P-f==w
        assert P-2*a==4*f-2*b-c-d-v-w and pair(B,w)==0
assert R+L==P-M and pair(R,R)==-2 and pair(R,L)==0
B=5*M-2*(a+b+c+d)-v
net=2*M-a-b-c-d
assert B+L-P-w==net
assert (pair(net,net),pair(B,net),pair(P,net),pair(B,v),pair(net,v))==(0,2,2,1,0)
assert 2*net-2*M+P-L==3*net-M-v-w
print("PASS: three numerical profiles, residual root, excluded triple center and two hyperelliptic models")
