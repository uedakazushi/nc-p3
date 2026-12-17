# 三割線の重なりから階数仮定を外す

[主原稿](../../sections/finite_adjacent_unit.tex)。[行列式比が1と異なる場合](finite-adjacent-invertible.md)の残りを扱う。比1で残る可逆な三表示の全域を対象とし、t は零でもよい。位置0,1の結線上の第三印と許容二印は単純とする。

次の Python 3 コードを一括実行する。使用した版は SymPy 1.14.0 と python-flint 0.9.0。列は X,Y,Z,T の各二行列の行優先順、行は辞書式順の二値三添字ごとに第一式から第四式。番号は零始まりで消去前の行列のものを保つ。整数係数多項式環で分母を払い、表の非零量に限って割る。各主元および U の行列式の可逆性と残りの六行六列が恒等的に零となることを調べる。

```python
from itertools import product
from sympy import Matrix, eye, symbols, Poly, cancel
from flint import fmpz_mpoly_ctx

paths = [
    [(29, 23), (0, 8), (16, 12), (25, 22), (8, 9), (3, 0), (7, 21), (24, 13), (11, 2), (5, 1), (17, 24), (21, 28), (26, 7), (12, 17), (27, 15), (4, 30), (10, 3), (18, 11), (15, 29), (31, 6), (23, 20), (2, 4), (1, 31), (6, 5), (19, 10), (22, 14)],
    [(20, 30), (0, 8), (11, 19), (8, 9), (21, 28), (1, 0), (15, 23), (25, 20), (7, 1), (3, 17), (17, 24), (19, 11), (5, 21), (16, 12), (28, 31), (27, 15), (24, 3), (2, 2), (31, 7), (23, 5), (6, 13), (18, 6), (14, 4), (30, 14), (22, 10), (26, 22)],
    [(10, 3), (19, 11), (26, 7), (17, 4), (27, 15), (16, 12), (0, 8), (1, 0), (5, 1), (2, 25), (8, 9), (3, 17), (21, 5), (18, 10), (22, 30), (24, 13), (11, 2), (15, 22), (30, 14), (4, 31), (7, 21), (31, 6), (9, 23), (6, 29), (14, 28), (23, 20)],
]


def check(case):
    a,n,u,b,d,f,g,t=symbols("a n u b d f g t")
    var=(a,n,u,b,d,f,g,t)
    ctx=fmpz_mpoly_ctx.get(tuple(map(str,var)))
    def poly(x):
        return ctx.from_dict({k:int(c) for k,c in Poly(x,*var,domain="ZZ").terms()})
    if case==1:
        a=1
    e=Matrix([a-1,int(case==1)])
    r=Matrix([n-1,int(case!=2)])
    psi=chi=Matrix([[1,0]])
    v=Matrix([[0,1]])
    A=eye(2)+e*psi
    C=eye(2)+r*chi
    B=[Matrix([[1-d,-b],[d,b]]),Matrix([[d,1],[d*u-b,u]]),Matrix([[1,0],[d,b]])][case]
    D=Matrix([[1,0],[g,f]])
    W=int(case!=1)*B.inv()-eye(2)
    V=D.inv()-eye(2)
    G=n/a*r*psi*W if case!=2 else r*v
    i=e*v*D
    F=chi.T*psi
    U=Matrix([[0,(V*r)[1]],[n*(W*e)[1]/a,t]])
    H=U*D.T
    m=-C.inv()*G*B
    k=-U.T*B.T
    l=-A.T*F.T*C.inv()
    j=-A*i*D.inv()
    assert (A*B+j*m-B-int(case!=1)*e*psi).applyfunc(cancel)==Matrix.zeros(2)
    assert (C*D+G*i-D-r*chi).applyfunc(cancel)==Matrix.zeros(2)
    assert (A*i+j*D).applyfunc(cancel)==Matrix.zeros(2)
    assert (C*m+G*B).applyfunc(cancel)==Matrix.zeros(2)
    assert (k.T*D.T+B*H).applyfunc(cancel)==Matrix.zeros(2)
    assert (F*A+C.T*l.T).applyfunc(cancel)==Matrix.zeros(2)
    assert (C*D+G*i-D*C-H.T*F.T).applyfunc(cancel)==Matrix.zeros(2)
    assert (A*B+j*m-B*A-k.T*l.T).applyfunc(cancel)==Matrix.zeros(2)
    blocks = {name: [Matrix(2, 2, lambda r, q: symbols(f"{name}{idx}{r+1}{q+1}"))
                     for idx in (1, 2)] for name in "XYZT"}
    X, Y, Z, T = blocks.values()
    equations = {}
    for x, y, w in product(range(2), repeat=3):
        triple = f"{x+1}{y+1}{w+1}"
        equations[1, triple] = ((A*Z[y]-Z[y]*A)[x,w] + (j*T[w])[x,y] - (l*Y[x])[w,y])
        equations[2, triple] = ((C*T[w]-T[w]*C)[x,y] + (G*Z[y])[x,w] - (F*X[x])[y,w])
        equations[3, triple] = ((X[x]*B-B*X[x])[y,w] + (Y[y]*m)[x,w] - (T[w]*k)[x,y])
        equations[4, triple] = ((Y[y]*D-D*Y[y])[x,w] + (X[x]*i)[y,w] - (Z[w]*H)[y,x])
    vs=[v for pair in blocks.values() for mat in pair for v in mat]
    M=Matrix(list(equations.values())).jacobian(vs)


    q=1-f-(n-1)*g
    units=[n,b,f,g]+[[a,a-1,d,q],[q],[a,a-1,n-1,d]][case]
    units=list(map(poly,units))
    assert all(h not in (0,1,-1) for h in units)
    def strip(v):
        assert v
        for h in units:
            while not v%h:
                v=v//h
        return v
    den=a*n*b*f
    assert strip(poly(den)) in (1,-1)
    assert strip(poly(cancel(den**2*U.det()))) in (1,-1)
    R=list(range(32))
    C=list(range(32))
    P={(i,j):poly(cancel(den*M[i,j])) for i in R for j in C}
    for i,j in paths[case]:
        assert i in R and j in C
        pivot=P[i,j]
        assert strip(pivot) in (1,-1),(case,i,j,pivot)
        R.remove(i)
        C.remove(j)
        for k in R:
            if not P[k,j]:
                continue
            for l in C:
                P[k,l]=pivot*P[k,l]-P[k,j]*P[i,l]
            if not any(P[k,l] for l in C):
                continue
            for h in units:
                while all(not P[k,l]%h for l in C):
                    for l in C:
                        P[k,l]=P[k,l]//h
    assert len(R)==len(C)==6 and not any(P[k,l] for k in R for l in C)
    print(case,len(paths[case]),"unit pivots, zero residual matrix")

for case in range(3):
    check(case)
```

```text
0 26 unit pivots, zero residual matrix
1 26 unit pivots, zero residual matrix
2 26 unit pivots, zero residual matrix
```
