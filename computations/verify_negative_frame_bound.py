"""Two Pfaffians and a rational specialization used for the free frame dimension bound."""
from itertools import combinations, product

import sympy as sp


def pf(M):
    if M.rows == 0:
        return sp.Integer(1)
    return sum((-1)**(j+1)*M[0, j]*pf(M.extract(rest, rest))
               for j in range(1, M.rows) if M[0, j] != 0
               for rest in [[i for i in range(1, M.rows) if i != j]])


def concurrent(a, b, fixed=0):
    # The central point is e_0. Absolute indices specify endpoint exceptions.
    e = sp.eye(4).columnspace()
    def pair(i, k):
        if i <= fixed:
            return (e[0], e[i]) if i == k else (e[i], e[0])
        if i == abs(k):
            return (e[0], e[i]) if k > 0 else (e[i], e[0])
        return e[i]+e[0], e[i]-e[0]
    tensor = sp.kronecker_product
    points, conditions = [], []
    for i in range(1, 4):
        x, u = pair(i, a)
        y, v = pair(i, b)
        if i <= fixed:
            points.extend([tensor(x,y), tensor(u,y)+tensor(x,v)])
            for j,k in product(e,repeat=2):
                conditions.append([(tensor(x,j),tensor(k,y))])
                conditions.append([(tensor(u,j),tensor(k,y)),(-tensor(x,j),tensor(k,v))])
        else:
            points.extend([tensor(x, y), tensor(u, v)])
            for r, t in [(x, v), (u, y)]:
                conditions.extend([(tensor(r, j), tensor(k, t))] for j, k in product(e, repeat=2))
    projection = sp.Matrix.hstack(*sp.Matrix.hstack(*points).T.nullspace()).T
    assert projection.rows == 10
    def condition(r, t):
        x, y = projection*r, projection*t
        return [x[i]*y[j]-x[j]*y[i] for i, j in combinations(range(10), 2)]
    return 45-sp.Matrix([[sum(column) for column in zip(*(condition(r,t) for r,t in row))]
                         for row in conditions]).rank()


def main():
    assert __debug__
    dimensions = [concurrent(*key) for key in [(0,0),(1,0),(0,1),(1,1),(1,-1),(1,2)]]
    assert dimensions == [11,11,11,11,11,12]
    print('PASS Q: three concurrent pairs', dimensions)
    for fixed in (1,2,3):
        for a,b in product(range(4),repeat=2):
            dim = concurrent(a,b,fixed)
            expected = 19 if 1 <= a == b <= fixed else 12 if a*b and a!=b else 11
            assert dim == expected, (fixed,a,b,dim)
        if fixed < 3:
            i = fixed+1
            assert concurrent(i,-i,fixed) == 11
    print('PASS Q: two opposite endpoints and all 48 cases with fixed tangent marks, dimensions 11, 12, 19')
    z = sp.symbols('z0:39')
    entries = {}
    for a,b,c,d in product(range(4),repeat=4):
        if a==b or c==d or c==(b^1) or a==(d^1) or (a,b)>=(c,d):
            continue
        value = z[len(entries)//2+1]
        entries[a,b,c,d] = value
        entries[c,d,a,b] = -value
    assert len(entries) == 76
    cross = [ij for ij in product(range(4),repeat=2) if ij[0]//2 != ij[1]//2]
    rad = [(i, i^1) for i in range(4)]
    def cut(indices, second=False):
        return sp.Matrix([[entries.get((d,a,b,c) if second else (a,b,c,d),0)
                           for c,d in indices] for a,b in indices])
    G = cut(cross+rad)
    P = pf(cut(cross,True))
    zero = {v:0 for v in z if v not in G[:8,:8].free_symbols}
    assert sp.expand(P.subs(zero)-pf(G[:4,:4])*pf(G[4:8,4:8])) == 0
    H = pf(cut([(0,0),(0,2),(0,3),(1,2),(2,0),(2,1),(2,2),(3,0)],True))
    h1 = z[10]*z[29]*(z[12]*z[5]-z[13]*z[4])
    h2 = z[28]*z[8]*(z[12]*z[22]-z[31]*z[9])
    assert sp.expand(H-h1-h2)==0
    for h, indices in ((h1,[0,2]),(h2,[1,3])):
        s = sp.symbols('s:4')
        scale = [1]*8+list(s)
        factors = {absvar:scale[i]*scale[j] for i,j in combinations(range(12),2)
                   for absvar in [G[i,j].as_coeff_Mul()[1]] if G[i,j]!=0}
        assert sp.expand(h.subs({v:v*t for v,t in factors.items()})
                         -h*s[indices[0]]*s[indices[1]])==0
    V = sp.Matrix([
        [1,0,0,0,0,0],[0,1,0,0,0,0],[0,1,1,0,0,0],[1,0,0,0,1,0],
        [0,3,-2,0,0,-3],[0,0,3,1,2,0],[-3,0,-2,-3,-1,0],[0,0,0,0,-2,2],
        [0,0,-2,-2,-2,2],[6,0,4,6,10,0],[0,2,5,3,2,-2],[0,0,-1,0,3,-3]])
    J = sp.diag(*([sp.Matrix([[0,1],[-1,0]])]*3))
    T = V*J*V.T
    values = {G[i,j].as_coeff_Mul()[1]:T[i,j]*G[i,j].as_coeff_Mul()[0]
              for i,j in combinations(range(12),2) if G[i,j]!=0}
    assert G.subs(values) == T
    assert V[:4,:].rank()==4 and V[4:8,:].rank()==4 and V.rank()==6
    assert T[:4,:4].rank()==2 and T[4:8,4:8].rank()==4
    assert all(values[z[i]] for i in (8,10,16,23,28,29,33,38))
    assert h1.subs(values) and h2.subs(values)
    # A planar four-point configuration in the second space.
    e = sp.eye(6).columnspace()
    v = {(i,i):sp.zeros(6,1) for i in range(4)}
    v[0,2],v[0,3],v[1,2],v[1,3] = e[0],e[2],e[1],e[3]
    v[2,0],v[2,1],v[3,0],v[3,1] = e[1]+e[4],e[0]+e[5],e[3]+e[5],e[2]-e[4]
    extra = sp.Matrix([[-2,3,0,-3,3,-3],[2,3,-2,1,2,2],
                       [0,-2,0,0,-3,-1],[0,0,0,0,-2,2]])
    for i in range(4):
        v[i,i^1] = -sum([v[i,k] for k in range(4) if i//2!=k//2],sp.zeros(6,1))
        v[i,4] = extra.row(i).T
    pairs = list(product(range(4),[0,1,2,4]))
    for i in range(4):
        assert sum([v[i,k] for k in range(4)],sp.zeros(6,1)) == sp.zeros(6,1)
        assert sp.Matrix.hstack(*[v[j,i] for j in range(4)]).rank()==3
        assert sp.Matrix.hstack(*[v[i,j] for j in range(5)]).rank()==3
        assert all(v[i,b].dot(J*v[a,i^1])==0 for a,b in pairs)
    W = sp.Matrix([[v[c,b].dot(J*v[a,d]) for c,d in pairs] for a,b in pairs])
    assert W.rank()==12
    print('PASS Q: planar incidence, second rank 12')
    print('PASS Q: cross constant, two weights, singular first block:',
          h1.subs(values),h2.subs(values))


if __name__ == '__main__':
    main()
