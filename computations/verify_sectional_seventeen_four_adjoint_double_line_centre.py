"""Check both plane models, crossed terminal points and the skew-line residual."""
from itertools import permutations, product

# Coordinates are L, b1,b1', b2,b2', b3,b3', e_A, e_B.
def vec(*entries):
    return tuple(entries)

def add(*vs):
    return tuple(map(sum, zip(*vs)))

def mul(n, x):
    return tuple(n*a for a in x)

def sub(x, *vs):
    return add(x, *(mul(-1, v) for v in vs))

def ip(x, y):
    return x[0]*y[0] - sum(a*b for a,b in zip(x[1:],y[1:]))

L, b1, n1, b2, n2, b3, n3, A, B = [vec(*(int(i==j) for j in range(9))) for i in range(9)]
heads, near = (b1,b2,b3), (n1,n2,n3)
R = [sub(b,n) for b,n in zip(heads,near)]
P0 = sub(mul(3,L),*heads,*near)
D = sub(L,b2,b3)
U = [tuple(near),tuple(sub(mul(2,L),heads[i],*(x for j in range(3) if j!=i for x in (heads[j],near[j]))) for i in range(3))]
planes = (L,sub(mul(2,P0),L))
P = sub(add(P0,D),A)
for j, i in product(range(2),(1,2)):
    assert sub(planes[j], B)==add(sub(D,B),R[1],R[2],U[j][1],U[j][2])
    assert ip(U[j][i],P0)==ip(U[j][i],P)==ip(U[j][i],R[i])==1
    assert ip(U[j][i],D)==ip(U[j][i],U[1-j][i])==0
    assert ip(U[j][i],U[1-j][3-i])==1
    assert ip(U[j][i],R[3-i])==0
for labels in permutations((1,2)):
    crossed = ((U[0][1],U[1][2]),(U[0][2],U[1][1]))
    assert sum(all(U[j][i] in crossed[labels.index(i)] for i in (1,2)) for j in (0,1))==1
for j in (0,1):
    C = U[1-j][0]
    residual=sub(P,U[j][1],U[j][2])
    assert ip(residual,C)==ip(sub(residual,C),R[0])==ip(C,C)==-1
    assert sub(residual,C,R[0])==sub(C,A)
print("Both plane models give the two crossed points and the incompatible pair of old lines.")
