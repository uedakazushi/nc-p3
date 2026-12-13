"""Rank-three canonical quadrics along a line of tangent sections."""
from itertools import combinations, combinations_with_replacement, product
from random import Random
from verify_free_genus_six_quadrics import check_sevenths
from flint import nmod_mat as Mat, nmod_poly as Poly

p = 1009
edges = list(combinations(range(4),2))
coords = list(combinations_with_replacement(range(6),2))


def space(seed,rank):
    rng=Random(seed)
    base=Mat(4,4,p)
    base[0,1]=base[1,0]=1
    L=[base]
    for _ in range(5):
        H=Mat(4,4,[rng.randrange(p) for _ in range(16)],p)
        H=H+H.transpose()
        if rank==2:
            H[2,3]=H[3,2]=0
        else:
            H[3,3]=0
        L.append(H)
    assert Mat([v.entries() for v in L],p).rank()==6
    return L


def wedge(X):
    return [X[i,k]*X[j,l]-X[i,l]*X[j,k]
            for a,b in coords for i,j in [edges[a]] for k,l in [edges[b]]]


def equations(L):
    q=[wedge(t) for t in L]
    rows=[]
    for i,j in combinations_with_replacement(range(5),2):
        rows.append([a-b-c for a,b,c in zip(wedge(L[i]+L[j]),q[i],q[j])])
    return Mat(rows,p)


def quad(v):
    H=Mat(6,6,p)
    for (i,j),a in zip(coords,v):
        H[i,j]=a
    return H+H.transpose()


def pencil(L):
    # The homogeneous degree-one syzygies.
    rows=[]
    for x in range(4):
        A=equations(L[:4]+[L[4]+x*L[5]])
        rows += [a+[x*t for t in a] for a in A.tolist()]
    K,n=Mat(rows,p).nullspace()
    print("linear",n)
    return [(quad([K[i,j] for i in range(21)]),quad([K[i+21,j] for i in range(21)])) for j in range(n)]


def minors(H):
    ix=list(combinations(range(6),4))
    grid=[e for e in product(range(5),repeat=len(H)) if sum(e)==4]
    rows=[]
    for e in grid:
        M=sum((z*h for z,h in zip(e,H)),Mat(6,6,p))
        rows.append([Mat(4,4,[M[i,j] for i in a for j in b],p).det()
                     for a,b in combinations_with_replacement(ix,2)])
    return Mat(rows,p)



def certify(eval_matrix, degree, bound, seed):
    """Certify full row rank everywhere on the projective line by determinants."""
    rng=Random(seed)
    samples=[eval_matrix(1,t) for t in range(degree+1)]
    m,n=samples[0].nrows(), samples[0].ncols()
    assert eval_matrix(0,1).rank()==m
    assert m*degree<=bound<p
    vand=Mat([[pow(x,j,p) for j in range(degree+1)] for x in range(degree+1)],p).inv()
    vals=Mat([X.entries() for X in samples],p)
    coef=[Mat(m,n,row,p) for row in (vand*vals).tolist()]
    values=[sum((pow(t,j,p)*c for j,c in enumerate(coef)),Mat(m,n,p)) for t in range(bound+1)]
    inv=Mat([[pow(x,j,p) for j in range(bound+1)] for x in range(bound+1)],p).inv()
    g=Poly([],p)
    for i in range(4):
        B=Mat(n,m,[rng.randrange(p) for _ in range(n*m)],p)
        D=Mat(bound+1,1,[(X*B).det() for X in values],p)
        f=Poly([int(a) for a in (inv*D).entries()],p)
        g=g.gcd(f)
        print("minor",m,n,f.degree(),g.degree())
        assert f.degree()==(6 if m==15 else 224)
        if g.degree()==0:
            return
    raise AssertionError(g)


def run():
    for rank in (1,2):
        L=space(1,rank)
        K,d=equations(L[:5]).nullspace()
        assert d==6
        M=minors([quad([K[i,j] for i in range(21)]) for j in range(d)])
        print(rank,M.rank())
        check_sevenths(M,p)
    certify(lambda s,t: equations(L[:4]+[s*L[4]+t*L[5]]),2,30,13)
    V=pencil(L)
    assert len(V)==6 and V[0][1].rank()==0
    H=[V[0]]+V[2:]
    certify(lambda s,t: minors([H[0][0]]+[s*u+t*v for u,v in H[1:]]),4,280,15)


if __name__=='__main__':
    run()
