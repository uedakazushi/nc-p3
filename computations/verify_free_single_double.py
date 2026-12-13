"""First derivatives of rulings, with a prescribed initial double site."""
from itertools import product, combinations_with_replacement
from random import Random
from flint import nmod_mat as Mat

p = 23
pairs = list(combinations_with_replacement(range(4), 2))
unit = [[int(i == j) for j in range(4)] for i in range(4)]


def sym(a, b):
    return [(a[i]*b[j]+a[j]*b[i]) % p for i,j in pairs]


def combine(x, y, c=1):
    return [(a+c*b) % p for a,b in zip(x,y)]


def columns(M, n):
    return [[int(M[i,j]) for i in range(M.nrows())] for j in range(n)]


def rank(rows):
    return Mat(rows,p).rank()


def points(eqs):
    for k in range(4):
        for t in product(range(p), repeat=3-k):
            a = [0]*k+[1]+list(t)
            N = eqs*Mat([sym(a,e) for e in unit],p).transpose()
            if N.rank() != 3:
                continue
            V,n = N.nullspace()
            b, = columns(V,n)
            if rank([a,b]) != 2:
                continue
            yield a,b


def ruling(eqs, a, b, rng):
    i = next(i for i,v in enumerate(a) if v)
    j = next(j for j,v in enumerate(b) if v)
    X = [v for l,v in enumerate(unit) if l != i]
    Y = [v for l,v in enumerate(unit) if l != j]
    J = eqs*Mat([sym(x,b) for x in X]+[sym(a,y) for y in Y],p).transpose()
    V,n = J.nullspace()
    assert n in [1,2]
    d = [0]*6
    for v in columns(V,n):
        d = combine(d,v,rng.randrange(1,p))
    da, db = d[:3], d[3:]
    da.insert(i,0)
    db.insert(j,0)
    u,v = sym(a,a),sym(b,b)
    du,dv = sym(a,da),sym(b,db)
    c = rng.randrange(1,p)
    dw = combine(du,dv,c)
    double = [combine(u,v,c),combine(dw,v,rng.randrange(p))]
    return n, double, [u,v,dw], [u,v,du,dv]


def example(kind, seed):
    rng = Random(seed)
    if kind == 'line':
        H = [sym(unit[0],unit[i]) for i in (1,2)]
    else:
        H = [[rng.randrange(p) if j < 3 else 0 for i,j in pairs] for _ in range(3)]
    F = H+[[rng.randrange(p) for _ in pairs] for _ in range(5-len(H))]
    if rank(F) != 5:
        return
    Q,n = Mat(F,p).nullspace()
    eqs = Mat(columns(Q,n),p)
    marks = {}
    for a,b in points(eqs):
        z = sym(a,b)
        if rank(H+[z]) == len(H):
            # Smooth base piece: one independent normal direction inside
            # the ternary net, none for a line.
            deriv = [sym(a,x) for x in unit]+[sym(b,x) for x in unit]
            if rank(deriv+H) != 7+(len(H)-2):
                continue
            loc = 'base'
        else:
            loc = 'outside'
        n,R,T,W = ruling(eqs,a,b,rng)
        if n == 2:
            if loc != 'base':
                continue
            loc = 'node'
        marks.setdefault(loc,[]).append((z,R,T,W))
    outside = marks.get('outside',[])
    for loc in ('base','node','outside'):
        for z,R,_,_ in marks.get(loc,[]):
            for y,_,_,W in outside:
                if rank([y,z]) != 2:
                    continue
                for x,_,T,_ in outside:
                    if rank([x,z]) == rank([x,y]) == 2 and rank(R+W+T) == 9:
                        yield loc
                        break
                else:
                    continue
                break
            else:
                continue
            break


if __name__ == '__main__':
    for kind in ('line','cubic'):
        found = {}
        for seed in (0,1):
            for loc in example(kind,seed):
                found.setdefault(loc,seed)
            if len(found) == 3:
                break
        print(kind,found,flush=True)
        assert len(found) == 3
