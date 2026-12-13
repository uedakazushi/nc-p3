"""A rank 28 witness on the branch with a nonsingular quadric fiber."""
from itertools import product, combinations
import os
import random
import subprocess
import sympy as s
from flint import nmod_mat
from verify_double_site_odd_matrix import pencil_data, system

K=range(4)
PRIME=1009


def witness():
    L,T,t=pencil_data()
    root=s.Rational(48527578,254452315)
    T[0]=T[0].subs(t,root)
    H,V,R,q,v=system(L,T)
    assert H.to_DM().rank()==28 and all(A.det()!=0 for A in L)
    basis=s.Matrix.hstack(*H.nullspace())[:24,:]
    z=s.symbols('z:4')
    vq=s.Poly(V.xreplace(dict(zip(q,basis*s.Matrix(z)))),*v)
    r=s.Poly(R,*v)
    C=s.Matrix([[r.coeff_monomial(m),vq.coeff_monomial(m)] for m in r.monoms()+vq.monoms()])
    u=C[0,0]*C[:,1]-C[0,1]*C[:,0]
    f=s.Poly(next(g for g in u if g!=0),*z).monic().as_expr()
    assert all(s.Poly(g,*z).rem(s.Poly(f,*z)).is_zero for g in u)
    assert s.hessian(f,z).rank()==4
    assert C[0,0]!=0 and basis.rank()==4
    w=s.Matrix([1,3,7,4])
    k=f.subs(dict.fromkeys(z,0))
    assert k!=0
    b=s.cancel(-k/(f.subs(dict(zip(z,w)))-k))
    scale=min(s.sqrt_mod(residue(b),PRIME,all_roots=True))
    assert scale
    return L,T,[scale*residue(e)%PRIME for e in basis*w]


def residue(x):
    n,d=s.fraction(x)
    return int(n)*pow(int(d),-1,PRIME)%PRIME


def recover(L,T,q):
    p=PRIME
    def form(i,a,b):
        return int(a==b==1) if min(a,b)==1 else residue(L[i][a-2,b-2])
    def known(key):
        vals=[]
        for j in K:
            if key[j]:continue
            i=(j+2)%4
            a,b,c=key[i-1],key[i],key[(i+1)%4]
            if not a or not c:
                x=0
            elif not b:
                x=int(a==c and a>1)
            elif a==1:
                x=form(i,b,c)
            elif c==1:
                x=form(i-1,a,b)
            elif b==1:
                x=residue(T[i][a-2,c-2])
            else:
                r=6*i+3*(b-2)
                x=[q[r],q[r+1],q[r+2],-q[r]][2*(a-2)+c-2]
            vals.append((-1)**i*x%p)
        assert len(set(vals))==1
        return vals[0]
    W={k:known(k) for k in product(K,repeat=4) if 0 in k}
    keys=list(product([1,2,3],repeat=4))
    pivot=[(0,2),(0,3),(2,0),(3,0)]
    def term(i):
        def entry(a,b):
            t=a+b
            return W[t[-i:]+t[:-i]]
        A=nmod_mat([[entry(a,b) for b in pivot] for a in pivot],p).inv()
        def value(k):
            t=k[i:]+k[:i]
            x=nmod_mat([[entry(t[:2],b) for b in pivot]],p)
            y=nmod_mat([[entry(a,t[2:])] for a in pivot],p)
            return int((x*A*y)[0,0])
        return [value(k) for k in keys]
    def column(i,a,b,k):
        t=k[i:]+k[:i]
        return form(i,t[0],t[1]) if t[2:]==(a,b) else 0
    C=nmod_mat([[column(i,a,b,k) for i in [0,2,1,3] for a,b in product([1,2,3],repeat=2)]
                for k in keys],p)
    assert C.rank()==34
    S,U=term(0),term(1)
    B=nmod_mat([row+[(x-y)%p] for row,x,y in zip(C.tolist(),S,U)],p)
    B,r=B.rref()
    assert r==34
    tf=[0]*36
    for row in B.tolist()[:r]:
        tf[next(i for i,e in enumerate(row) if e)]=int(row[-1])
    for k,row,s0 in zip(keys,C.tolist(),S):
        W[k]=(s0-sum(int(e)*f for e,f in zip(row[:18],tf)))%p
    return W


def relations(W):
    rel=[]
    for i in K:
        def entry(a,b):
            t=a+b
            return W[t[-i:]+t[:-i]]
        pairs=list(product(K,repeat=2))
        M=nmod_mat([[entry(a,b) for a in pairs] for b in pairs],PRIME)
        M,r=M.rref()
        assert r==6
        rel.append([s.Matrix(4,4,[int(e) for e in row]) for row in M.tolist()[:6]])
    return rel


def point_algebra(rel,hyperplane):
    coords = s.symbols('a b c d')
    M = s.Matrix.vstack(*[s.Matrix(coords).T*A for A in rel])
    def fmt(x):
        return str(x).replace('**','^')
    polys = []
    for I in combinations(range(6),4):
        denom,f = s.Poly(M.extract(I,K).det(method='domain-ge'),*coords).clear_denoms(convert=True)
        assert denom%PRIME
        polys.append(fmt(f.as_expr()))
    form = fmt(sum(i*j for i,j in zip(coords,hyperplane)))
    code = [f'ring r={PRIME},(a,b,c,d),dp;short=0;ideal F='+','.join(polys)+';poly l='+form+';ideal H;']
    for i in K:
        chart = ','.join([str(x) for x in coords[:i]]+[str(coords[i])+'-1'])
        code.append('H=std(F+ideal(l,'+chart+'));print(H[1]);')
    code.extend(['H=std(F+ideal(l-1));print(vdim(H));ideal B=kbase(H);int j;',
                 'for(j=1;j<=size(B);j++){print(string(B[j]));}'])
    for x in coords:
        code.append('for(j=1;j<=size(B);j++){print(string(reduce('+str(x)+'*B[j],H)));}')
    res = subprocess.run([os.environ.get('SINGULAR_BIN','Singular'),'-q'],input='\n'.join(code+['quit;']),
                         text=True,capture_output=True,check=True)
    data = [r for r in res.stdout.splitlines() if r and not r.startswith('//')]
    assert data[:5]==['1']*4+['20'] and len(data)==105
    def poly(line):
        return s.Poly(s.sympify(line.replace('^','**')),*coords)
    ids = {poly(f).monoms()[0]:j for j,f in enumerate(data[5:25])}
    matrices = []
    for i in K:
        rows = []
        for line in data[25+20*i:45+20*i]:
            row = [0]*20
            for m,c in poly(line).terms():
                if c:
                    row[ids[m]]=int(c)%PRIME
            rows.append(row)
        matrices.append(nmod_mat(rows,PRIME).transpose())
    return matrices,ids[(0,0,0,0)]


def conormals(tensor):
    rel = relations(tensor)
    rng = random.Random(772)
    a,unit = point_algebra(rel[0],[rng.randrange(1,30) for _ in K])
    ident = nmod_mat([[int(i==j) for j in range(20)] for i in range(20)],PRIME)
    zero = ident*0
    def partner(p,point,reverse=False):
        eq = [[sum((point[j]*int(A[k,j] if reverse else A[j,k]) for j in K),zero) for k in K] for A in rel[p]]
        for _ in range(12):
            rows = []
            for _ in range(3):
                weights = [rng.randrange(PRIME) for _ in eq]
                rows.append([sum((m*c for m,c in zip(column,weights)),zero) for column in zip(*eq)])
            rows.append([ident*rng.randrange(1,PRIME) for _ in K])
            M = nmod_mat([[int(rows[i][j][r,t]) for j in K for t in range(20)]
                          for i in K for r in range(20)],PRIME)
            if M.rank()==80:
                break
        else:
            raise AssertionError('missing invertible evaluation chart')
        inv = M.inv()
        other = [nmod_mat([[int(inv[20*j+r,60+t]) for t in range(20)] for r in range(20)],PRIME) for j in K]
        assert all(sum((x*y for x,y in zip(row,other)),zero).rank()==0 for row in eq)
        return other
    def equal(x,y):
        return all((a*b-c*d).rank()==0 for a,c in zip(x,y) for b,d in zip(y,x))
    b = partner(0,a)
    c = partner(1,b)
    d = partner(2,c)
    assert equal(a,partner(3,d)) and equal(d,partner(3,a,True))
    rows = [[int(M[i,unit]) for i in range(20)] for x,y,z,w in product(a,b,c,d) for M in (x*y*z*w,)]
    assert nmod_mat(rows,PRIME).rank()==20


if __name__=='__main__':
    conormals(recover(*witness()))
    print('PASS: quadric over Q and finite conormal test modulo 1009.')
