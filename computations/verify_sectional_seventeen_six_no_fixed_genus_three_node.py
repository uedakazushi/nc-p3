"""Check the proper-center net, excess chain and projection degrees in both profiles."""
import sympy as sp

M,e1,e2,c,j,k,l,e7,e8 = [sp.eye(9).col(i) for i in range(9)]
metric = sp.diag(1,*[-1]*8)


def pair(x,y):
    return (x.T * metric * y)[0]


H = 5*M-2*(e1+e2+c)-j-k-l-e7-e8
net = 2*M-c-j-e8
A = M-e1-e2
L1 = M-e1-c-j
G = L1+j-e7
for C,J,eps in [(M-e2-k-l,0*M,0),(M-e2-j-k,j-l,1)]:
    assert H-net == A+C+G+J
    assert [pair(H,x) for x in (A,C,G,J)] == [1,1,0,0]
    assert [pair(net,x) for x in (A,C,G,J)] == [2,2-eps,1,eps]
    assert [pair(G,x) for x in (G,A,C)] == [-2,0,1]
    assert pair(net,net)==1 and pair(H,net)==6
    assert pair(H-G,H-G)-1 == 5
    assert pair(H-G,H-G)-2 == 4
    assert 1+1+eps+pair(net,A)+pair(net,C)==6
assert net==L1+e1+M-e8 and pair(H,e1)==2 and pair(net,L1)==0
# Internal components have zero residual projection degree for both shared chains.
for chain in [(L1,j-k,k-e7),(L1,j-k,k-l,l-e7)]:
    assert sum(chain,0*M)==G
    assert [pair(H-G,x) for x in chain]==[1]+[0]*(len(chain)-2)+[1]
    assert pair(net,chain[1])==1
print("PASS: both fixed-divisor profiles, projected degrees, shared interiors and forced tangent conic")
