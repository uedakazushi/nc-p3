"""Check the two distinct-line clusters with a single conductor."""
from itertools import combinations
import sympy as sp

M,a,b,c,j,k,l,e7,e8 = [sp.eye(9).col(i) for i in range(9)]
metric = sp.diag(1,*[-1]*8)


def pair(x,y):
    return (x.T*metric*y)[0]


P = 4*M-2*a-2*b-c-j-k-l
H = P+M-c-e7-e8
A, L, C = M-a-b, M-a-c-j, M-a-k-l
D0 = 2*M-c-j-e7
U, V1, V2 = a-b, M-a-c, M-b-c
J0 = 2*M-a-b-c
chain = [U,L,j-e7,e7-e8]
G = sum(chain,sp.zeros(9,1))
assert H-D0 == A+C+G and P-M == A+L+C+U
assert C == J0-V2-k-l
assert chain == [V2-V1,V1-j,j-e7,e7-e8]
assert [[pair(x,y) for y in chain] for x in chain] == [
    [-2,1,0,0],[1,-2,1,0],[0,1,-2,1],[0,0,1,-2]]
assert [pair(C,x) for x in chain]==[1,0,0,0]
assert all(pair(A,x)==pair(H,x)==0 for x in chain)
assert [pair(D0,x) for x in (H,A,C,G)]==[6,2,2,1]
for four in combinations(range(8),4):
    assert 0<len(set(four)&set(range(5)))<5
assert pair(H-G,H-G)-1==5
print("PASS: reduced fixed cycles, adjoint chain, center profile and projection multiplicities")
