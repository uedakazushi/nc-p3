"""Check the two direction clusters and their forced exceptional multiplicities."""
from itertools import combinations
import sympy as sp

M, a, a2, c, j, u, v = [sp.eye(7).col(i) for i in range(7)]
metric = sp.diag(1,*[-1]*6)


def pairing(x, y):
    return (x.T*metric*y)[0]


P = 4*M-2*a-2*a2-c-j-u-v
H = P+M-c
A = M-a-a2
L = M-a-c-j
U = a-a2
for touching in (False, True):
    # Transverse case: c,u and j,v. Tangent case: c,j,u,v.
    C = c-(j if touching else u)
    arms = [U, C, j-u, u-v] if touching else [U, C, j-v]
    tree = [L,*arms]
    coefficients = [2,1,1,2,1] if touching else [2,1,1,1]
    assert sum((k*x for k,x in zip(coefficients,tree)),A) == P-M
    assert all(pairing(x,x)==-2 and pairing(x,A)==0 and pairing(P,x)==0 for x in tree)
    assert all(pairing(H,x)==int(x==C) for x in tree)
    edges = {(i,jj) for i,jj in combinations(range(len(tree)),2) if pairing(tree[i],tree[jj])}
    assert edges == ({(0,1),(0,3),(2,3),(3,4)} if touching else {(0,1),(0,2),(0,3)})
    minimal = [1]*len(tree)
    while True:
        increased = [max(m,(sum(minimal[k]*pairing(x,tree[k]) for k in range(len(tree))
                                  if k!=i)-pairing(H,x)+1)//2)
                     for i,(x,m) in enumerate(zip(tree,minimal))]
        if increased == minimal:
            break
        minimal = increased
    assert minimal == coefficients
print("PASS: both clusters, stationary branches, intersection trees and minimal fixed cycles")
from itertools import combinations_with_replacement

for required, length in ((2,4),(3,6)):
    for seq in combinations_with_replacement(range(3),length):
        multiplicities = seq[::-1]
        if sum(multiplicities)>=required:
            assert all(sum(multiplicities[:i])>=i for i in range(1,required+1))
for touching in (False,True):
    D0 = 2*M-c-j-(u if touching else v)
    C = c-(j if touching else u)
    assert pairing(D0,D0)==1 and pairing(H,D0)==6 and pairing(A,D0)==2
    assert pairing(C,D0)==int(not touching)
print("PASS: forced curvilinear net, birational degree and both stationary branch degrees")
