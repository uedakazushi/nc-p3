"""Check the short and long chain classes, contact weights and special line pencil."""
import sympy as sp

M,a,b,c,j,k,l,e7,e8 = [sp.eye(9).col(i) for i in range(9)]
metric = sp.diag(1,*[-1]*8)


def pair(x,y):
    return (x.T*metric*y)[0]


P=4*M-2*a-2*b-c-j-k-l
H=P+M-c-e7-e8
D0=2*M-a-j-e8
A=M-a-b
L1=M-a-c-j
V1,V2=M-a-c,M-b-c
E=a-c
second=[E,A-e8]
for shared_length in (0,1,2):
    if shared_length==0:
        C=M-b-k-l
        first=[L1,j-e7]
        extra=0*M
    elif shared_length==1:
        C=M-b-j-k
        first=[L1,j-l,l-e7]
        extra=j-l
    else:
        C=M-b-j-k
        first=[L1,j-k,k-l,l-e7]
        extra=j-l
    G1,G2=sum(first,0*M),sum(second,0*M)
    assert H-D0 == C+e8+G1+G2+extra
    assert G1==V1-e7 and G2==V2-e8
    assert [pair(D0,v) for v in (G1,G2,C,extra)]==[1,1,2-int(shared_length>0),int(shared_length>0)]
    assert pair(G1,G2)==0
    for chain,branch in ((first,C),(second,e8)):
        assert sum(pair(branch,v) for v in chain)==1
        for i,v in enumerate(chain):
            assert pair(v,v)==-2 and pair(H,v)==0
            assert all(pair(v,w)==int(abs(i-t)==1) for t,w in enumerate(chain) if i!=t)
    assert D0 == L1+c+(M-e8)
assert pair(H,c)==2
print("PASS: three first-chain profiles, second chain, contact cycles and forced plane class")
