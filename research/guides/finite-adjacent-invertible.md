# 隣接二位置の可逆ブロックと四表示

[主原稿](../../sections/finite_adjacent_invertible.tex)。[隣接二位置の階数一の場合](finite-adjacent-pair-bound.md)に残る可逆ブロックを扱う。二印と各第三印は単純で、三割線は位置0,1だけにある。行列式比が1の場合は含めない。

次の Python 3 コードを一括して実行する。検算環境は SymPy 1.14.0 と python-flint 0.9.0 である。整数係数多項式で分母を払い、四表示ごとに非零性が証明された因子だけを単元とする。主元の行番号と列番号は零から始め、行列から消した後も元の番号を用いる。四式の三引数を辞書式順で動かし、各三引数で第一式から第四式までをこの順に置く。列は X,Y,Z,T それぞれ二行列の行優先順である。

消去後の各行は、初めの分母 den を掛けた行列に通常の消去を施したものの scale 倍である。表示0の行加算にもその倍率を織り込む。最後の剰余は多変数多項式の整除を直接検査する。数値特殊化、素数還元、一般位置の仮定を用いない。

```python
from itertools import product
from sympy import Matrix, eye, symbols, Poly, cancel
from flint import fmpz_mpoly_ctx

paths = [
    [(20, 30), (25, 22), (0, 8), (1, 0), (28, 21), (29, 23), (5, 1), (8, 9), (16, 12), (17, 4), (21, 5), (24, 13), (30, 15), (31, 7), (11, 3), (18, 11), (2, 2), (3, 10), (26, 14), (22, 28), (14, 20), (19, 6), (6, 31), (10, 27), (23, 29)],
    [(29, 21), (0, 8), (16, 12), (25, 20), (8, 9), (24, 13), (31, 23), (5, 1), (1, 0), (27, 19), (17, 24), (21, 5), (22, 7), (6, 3), (19, 11), (30, 15), (2, 2), (18, 6), (23, 29), (26, 17), (4, 30), (7, 31), (3, 16), (15, 22), (11, 14)],
    [(11, 19), (15, 23), (25, 20), (29, 21), (0, 8), (1, 0), (23, 10), (3, 17), (4, 30), (5, 1), (21, 5), (12, 31), (16, 12), (17, 4), (27, 6), (30, 15), (7, 11), (24, 13), (31, 14), (8, 9), (18, 27), (22, 7), (6, 3), (2, 2)],
    [(8, 25), (13, 29), (12, 21), (0, 24), (9, 20), (11, 19), (7, 11), (15, 23), (24, 13), (18, 27), (17, 4), (22, 31), (21, 5), (1, 0), (4, 28), (5, 1), (16, 12), (6, 3), (3, 10), (31, 6), (27, 15), (30, 14), (26, 7), (2, 2), (23, 17)],
]

def check(case):
    a,n,z,b,d,f,g,t,u,p=symbols("a n z b d f g t u p")
    var=(a,n,z,b,d,f,g,t,u,p)
    ctx=fmpz_mpoly_ctx.get(tuple(map(str,var)))
    def poly(x):
        return ctx.from_dict({k:int(c) for k,c in Poly(x,*var,domain="ZZ").terms()})
    def mat(q,b,d):
        return Matrix([[1-q*z*d,-q*z*b],[d,b]])
    def alt(b,d,u):
        return Matrix([[d,1],[d*u-b,u]])
    psi=chi=Matrix([[1,0]])
    v=Matrix([[0,1]])
    if case:
        z=1/a-1
    if case==2:
        n=1
    if case==3:
        n=a
    e=Matrix([a-1,int(case==0)])
    A=eye(2)+e*psi
    B=alt(b,d,u) if case else mat(a,b,d)
    if case<=1:
        r=Matrix([n-1,1])
        D=mat(n,f,g)
    elif case==2:
        r=Matrix([p,z])
        D=Matrix([[f,g],[1,0]])
    else:
        r=Matrix([a-1,0])
        D=alt(f,g,p)
    C=eye(2)+int(case!=2)*r*chi
    W=int(case==0)*B.inv()-eye(2)
    V=int(case!=3)*D.inv()-int(case!=2)*eye(2)
    assert cancel((psi*W*e)[0]-a*z)==cancel((chi*V*r)[0]-n*z)==0
    G=n*r*psi*W
    i=e*chi*V*D/(a*n*z)
    F=chi.T*psi
    U=W*e*(V*r).T/(a*z)+(t if case else t/z)*v.T*v
    H=U*D.T
    m=-C.inv()*G*B
    k=-U.T*B.T
    l=-A.T*F.T*C.inv()
    j=-A*i*D.inv()
    assert cancel(U.det()-(n*z*t if case else n*t))==0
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

    units=[a,b,t]+[[n,z,d,f,g],[n,f,g,a-1],[g,a-1],[f,a-1]][case]
    units=list(map(poly,units))
    def strip(v):
        assert v
        for q in units:
            while not v%q:
                v=v//q
        return v
    den=[a*n*z*b*f,a*n*f,a*g*(a-1),a*(a-1)][case]
    R=list(range(32))
    C=list(range(32))
    P={(i,j):poly(cancel(den*M[i,j])) for i in R for j in C}
    # In case 0 add row 7 / (n*z) to row 23 after 24 ordinary pivots.
    # Track independent row scalings to carry out this addition exactly.
    scale={i:poly(1) for i in R}
    for count,(i,j) in enumerate(paths[case]):
        if case==0 and count==24:
            for l in C:
                P[23,l]=poly(n*z)*scale[7]*P[23,l]+scale[23]*P[7,l]
            scale[23]=scale[23]*scale[7]*poly(n*z)
        pivot=P[i,j]
        assert strip(pivot) in (1,-1),(case,count,i,j,pivot)
        R.remove(i)
        C.remove(j)
        for k in R:
            if not P[k,j]:
                continue
            for l in C:
                P[k,l]=pivot*P[k,l]-P[k,j]*P[i,l]
            scale[k]=scale[k]*pivot
            if not any(P[k,l] for l in C):
                continue
            for q in units:
                while not scale[k]%q and all(not P[k,l]%q for l in C):
                    for l in C:
                        P[k,l]=P[k,l]//q
                    scale[k]=scale[k]//q
    if case==0:
        h=poly((a*z+a-1)*(b+(a-1)*d)-(a-1))
        assert not P[7,24]%h and strip(P[7,24]//h) in (1,-1)
        assert not (P[7,19]+scale[7]*poly(den*a*f*n**2*t*z))%h
    if case==1:
        w=poly(d*u-b)
        assert not P[14,28]%w and strip(P[14,28]//w) in (1,-1)
    if case==2:
        assert not P[14,18]%poly(p) and strip(P[14,18]//poly(p)) in (1,-1)
    if case==3:
        assert strip(P[14,18]) in (1,-1)
    print(case,len(paths[case]),"checked")

for case in range(4):
    check(case)
```

```text
0 25 checked
1 25 checked
2 24 checked
3 25 checked
```
