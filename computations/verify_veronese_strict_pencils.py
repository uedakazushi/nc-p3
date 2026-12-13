"""Strict incidence bounds for pencils with a noncyclic root."""
from itertools import combinations, combinations_with_replacement, product
from random import Random

from flint import nmod_mat as Mat
from sympy import Matrix, eye, I, zeros

from verify_veronese_quadric_coranks import strata, restrict, triples, exterior, form

P = 101


def reduce_matrix(A):
    values = []
    for v in A:
        a, b = v.expand().as_real_imag()
        assert a.is_Integer and b.is_Integer
        values.append((int(a)+10*int(b)) % P)
    return Mat(A.rows, A.cols, values, P)


def avoids(L, n, k, seed):
    """A linear system of dimension n with no nonzero member of rank below k."""
    from math import comb
    rng = Random(seed)
    s = L[0].nrows()
    V = [sum((t*rng.randrange(P) for t in L), Mat(s,s,P)) for _ in range(n)]
    if n == 1:
        return V[0].rank() >= k
    A = list(combinations(range(s), k))
    grid = [e for e in product(range(k+1),repeat=n) if sum(e)==k]
    assert len(grid)==comb(n+k-1,k)
    rows = []
    for e in grid:
        H = sum((v*f for v,f in zip(V,e)), Mat(s,s,P))
        rows.append([Mat(k,k,[H[i,j] for i in a for j in b],P).det()
                     for a,b in combinations_with_replacement(A,2)])
    return Mat(rows,P).rank() == len(grid)


def strict_bounds(data):
    # s: (second column, largest d given these leading columns)
    pairs = {3:[(2,5),(3,6)],4:[(2,7),(3,8),(4,9)],
             5:[(4,10),(5,12)],6:[(2,11),(3,11),(4,13)],7:[(3,14)]}
    counts = {}
    for s,c,p,ix,sg,M in data:
        if s not in pairs or all(c>d+1 for t,d in pairs[s]):
            continue
        L = [reduce_matrix(h) for h in restrict(p,ix,M)]
        for t,d in pairs[s]:
            n = d+2-c
            if n>0:
                counts[s,t] = counts.get((s,t),0)+1
                assert any(avoids(L,n,s-t+1,j) for j in range(5)), (s,c,p,sg,n,s-t+1)
    print(counts)


def repeated(data):
    from sympy import diag, symbols, Poly
    rng = Random(453)
    t = symbols("t")
    count = 0
    for s,c,p,ix,sg,M in data:
        if s!=2 or c>5:
            continue
        R = Matrix([list(h) for h in restrict(p,ix,M)]).T
        if c+R.rank()!=6:
            continue
        count += 1
        sizes = list(map(sum,p))
        labels = [i for i,d in enumerate(sizes) for _ in range(d)]
        rows = Matrix([[sum(labels[j]==i for j in a) for i in range(len(p))]
                       for a in triples])
        L = Matrix([sizes]).col_join(rows[ix,:]).nullspace()
        for _ in range(30):
            v = sum((h*rng.randint(-9,9) for h in L), zeros(len(p),1))
            if len(set(v))==len(p) and [j for j,w in enumerate(rows*v) if w==0]==ix:
                break
        else:
            raise AssertionError(p)
        blocks = []
        for i,part in enumerate(p):
            for d in part:
                H = v[i]*eye(d)
                for j in range(d-1):
                    H[j,j+1] = 1
                blocks.append(H)
        star,_ = exterior(p)
        E = Matrix.hstack(*(star-sg*eye(20)).nullspace())
        q = form(diag(*blocks),E)
        assert q.rank()==8
        B = restrict(p,list(range(20)),star-sg*eye(20))
        K = Matrix.hstack(*q.nullspace())
        for _ in range(3):
            y = sum((w*rng.randint(-6,6) for w in R.nullspace()),zeros(21,1))
            r = sum((a*h for a,h in zip(y,B)),zeros(10))
            assert (K.T*r*K).expand() == zeros(2), (p,ix,sg,K.T*r*K)
            f = Poly((q+t*r).det(method='domain-ge'),t,extension=I)
            if f.degree()==10 and f.sqf_part().degree()>5:
                break
        else:
            raise AssertionError((p,sg,f))
    assert count == 11
    print(count,"repeated")


def distinct():
    from sympy import diag, symbols, Poly
    star, _ = exterior(((2,), (2,), (2,)))
    K = Matrix.hstack(*(star-eye(20)).nullspace())
    J = diag(*([Matrix([[0,1],[1,0]])]*3))
    def block(a,b):
        return Matrix([[a+b,a-b],[a-b,a+b]])/2
    S = diag(eye(2), block(2,-3), block(4,-5))
    N = diag(*(Matrix([[v,1],[0,v]]) for v in (1,2,-3)))
    if form(N,K).rank() != 8:
        N = diag(J[:2,:2],eye(4))*N*diag(J[:2,:2],eye(4))
    assert form(N,K).rank() == form(S,K).rank() == 8
    R = eye(6)
    for v in [[1,3,-2,1,4,1], [1,2,4,3,1,2], [3,-1,1,0,3,2], [2,1,3,-1,2,0]]:
        x = Matrix(v)
        R = (eye(6)-2*x*x.T*J/(x.T*J*x)[0])*R
    assert R.det() == 1 and R.T*J*R == J
    t = symbols('t')
    A = diag(1,1,2,2,-3,-3)
    P = form(A,K)
    assert P.rank()==6
    for B in (S,N):
        Q = form(R*B*R.inv(), K)
        f = Poly((P+t*Q).det(method='domain-ge'),t)
        print(f.degree(),f.sqf_part().degree())
        assert f.degree() == 8 and f.sqf_part().degree() == 5


if __name__ == '__main__':
    data = list(strata())
    strict_bounds(data)
    distinct()
    repeated(data)
