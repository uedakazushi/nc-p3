"""Check exceptional-value supports and the two special composite ray cycles."""
from itertools import combinations
import sympy as sp

M,e1,e2,c,j,k,l,e7,e8=[sp.eye(9).col(i) for i in range(9)]
metric=sp.diag(1,*[-1]*8)


def pair(x,y):
    return (x.T*metric*y)[0]


P=4*M-2*e1-2*e2-c-j-k-l
H=P+M-c-e7-e8
A=M-e1-e2
L1=M-e1-c-j
C=M-e2-k-l
f=M-c
V=M-e2-c-e8
E=c-j-e8
assert H-2*f==A+C+L1+(j-e7)+E
assert [pair(H,x) for x in (L1,j-e7,E,V,e1,e2,e8)]==[0,0,0,0,2,2,1]
assert V+e8+e2==f
assert 2*M-c-e7-e8==L1+e1+(M-e8)+(j-e7)
for group,c_support in [({0,2,6},{0,3,5}),({0,2,5,6},{0,2,3}),
                        ({0,2,3,5,6},{0,2,3})]:
    possibilities=[]
    for four in map(set,combinations(range(8),4)):
        if 4 in four or len(c_support & four)!=1 or (7 in four and 1 not in four):
            continue
        if group<=four or not group&four:
            possibilities.append(four)
    assert possibilities==([{0,1,2,6}] if len(group)==3 else [])
assert 2*3+13<20
print("PASS: unique off-line candidate, composite fixed chain, both special ray fibers and mark bound")
