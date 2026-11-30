"""Check the two adjoint chains, inverse-net weights and stationary exceptional cycles."""
from itertools import combinations,product
import sympy as sp

M,e1,e2,c,j1,j2,u,e7,e8 = [sp.eye(9).col(i) for i in range(9)]
metric = sp.diag(1,*[-1]*8)


def pair(x,y):
    return (x.T*metric*y)[0]


P = 4*M-2*e1-2*e2-c-j1-j2-u
H = P+M-c-e7-e8
A = M-e1-e2
V1,V2 = M-e1-c,M-e2-c
L1,L2 = V1-j1,V2-j2
net = 2*M-c-j1-j2
for near in (False,True):
    next_point = j1 if near else u
    C = c-next_point
    G1,G2 = V1-e7,V2-e8
    extra = j1-u if near else 0*M
    assert H-net == A+C+G1+G2+extra
    assert [pair(net,x) for x in (H,A,C,G1,G2,extra)]==[6,2,int(not near),1,1,int(near)]
    for g in (G1,G2):
        assert pair(g,g)==-2 and pair(H,g)==0 and pair(C,g)==1
    assert pair(G1,G2)==0
    group1={0,2,5,6} if near else {0,2,6}
    group2={1,3,7}
    c_visits={0,1,2 if near else 5}
    for four in map(set,combinations(range(8),4)):
        if 4 in four or len(c_visits & four)!=1:
            continue
        assert any(bool(g & four) and bool(g-four) for g in (group1,group2))

for w1,w2 in product((1,2),repeat=2):
    h=w1+w2-2
    inverse=[5-2-w1,5-2-w2,5-w1-w2]
    assert min(inverse)>=1 and 10-2-w1-w2 == 6-h
print("PASS: both crossing chains, contraction bounds, transformed weights and two stationary values")
# W is the image of the first exceptional over the short-side proper j2.
through_j2 = M-e2-c-j2
ordinary_second_line = M-j1
assert net == through_j2+e2+ordinary_second_line
assert net == 2*through_j2+2*e2+(c-j1)+j2
assert pair(H,e2)==2 and pair(H,j2)==1
print("PASS: both special direction conics and their residual cycle degrees")
