"""Canonical quadrics on the ordered rank-two section, reduced modulo 101."""
from itertools import combinations, combinations_with_replacement, product
from math import prod
from flint import nmod_mat as Mat

p=101
pairs=list(combinations_with_replacement(range(4),2))
alt=list(combinations(range(4),2))
coords=list(combinations_with_replacement(range(6),2))


def multiply(A,B):
    w = [0]*100
    for i,j,k,l in product(range(4),repeat=4):
        x = pairs.index(tuple(sorted((i,k))))
        y = pairs.index(tuple(sorted((j,l))))
        w[10*x+y] += int(A[i,j]*B[k,l])
    return w


def kernel():
    sym=[]
    for i,j in pairs:
        A=Mat(4,4,p)
        A[i,j]=A[j,i]=1
        sym.append(A)
    skew=[]
    for i,j in alt:
        A=Mat(4,4,p)
        A[i,j],A[j,i]=1,-1
        skew.append(A)
    rows = [
        [17,72,97,8,32,15,63,97,57,60],
        [83,48,100,26,12,62,3,49,55,77],
        [97,98,0,89,57,34,92,29,75,13],
        [40,3,2,3,83,69,1,48,87,27],
        [54,92,3,67,28,97,56,63,70,29],
    ]
    assert Mat(rows,p).rank()==5
    basis=[sum((v*z for v,z in zip(sym,row)),Mat(4,4,p)) for row in rows]
    R=Mat([multiply(a,b) for a in basis for b in sym],p)
    assert R.rank()==40
    L=Mat(R.tolist()+[multiply(skew[i],skew[j]) for i,j in coords],p)
    assert L.rank()==55
    K,d=L.transpose().nullspace()
    assert d==16
    T=Mat([[K[i,j] for i in range(50,71)] for j in range(d)],p)
    T,r=T.rref()
    assert r==6
    H=[]
    for k in range(r):
        A=Mat(6,6,p)
        for v,(i,j) in enumerate(coords):
            A[i,j]=T[k,v]
        H.append(A+A.transpose())
    return H


def check_sevenths(values, prime):
    """Recover quartic coefficients, then multiply spans by the six variables."""
    grid = [e for e in product(range(5), repeat=6) if sum(e) == 4]
    assert len(grid) == 126 and values.rank() == 105
    vand = Mat([[prod(pow(u,i,prime) for u,i in zip(e,f)) % prime
                 for f in grid] for e in grid], prime)
    coeff = (vand.inv()*values).transpose().tolist()
    for degree, dimension, target in [(5,252,246),(6,462,461),(7,792,792)]:
        exps = [e for e in product(range(degree+1),repeat=6) if sum(e)==degree]
        pos = {e:i for i,e in enumerate(exps)}
        assert len(pos) == dimension
        shifts = [[pos[tuple(t+int(i==j) for i,t in enumerate(v))] for v in grid]
                  for j in range(6)]
        rows = []
        for a in coeff:
            for shift in shifts:
                y = [0]*dimension
                for u,v in zip(a,shift):
                    y[v] = u
                rows.append(y)
        reduced,r = Mat(rows,prime).rref()
        assert r == target
        print("degree", degree, "rank", r, "of", dimension)
        grid,coeff = exps,reduced.tolist()[:r]


def minors(H):
    ix=list(combinations(range(6),4))
    grid=[e for e in product(range(5),repeat=6) if sum(e)==4]
    rows=[]
    for e in grid:
        M=sum((z*h for z,h in zip(e,H)),Mat(6,6,p))
        rows.append([Mat(4,4,[M[i,j] for i in a for j in b],p).det()
                     for a,b in combinations_with_replacement(ix,2)])
    check_sevenths(Mat(rows,p),p)
    print("PASS: symmetric products 40, total 55, kernel 6, quartics 105 of 126, sevenths 792 of 792")


if __name__=='__main__':
    minors(kernel())
