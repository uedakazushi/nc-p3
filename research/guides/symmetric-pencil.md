# 位数三と六で二重固有値が原始根の場合

[対称切断](../../sections/graded_symmetric_pencil.tex)で使う計算。文字順は x,y,b,c。l²+nl+1=0 の二つの根は共役なので各符号 n に対して片方で十分である。まず重根の場合の行列式に共通零点がないことを有理数体の Gröbner 基底で検査する。二切断が階数二のブロック三つに分かれること、各型の復元と閉包の議論は本文による。

巡回展開では両端の縮約が階数二の二表示と階数一の表示を使う。法97の階数は標数零での下界にのみ使う。出力は隣接切断、一文字、左右延長の交叉次元二つ、反対切断（階数一表示は省略）、三次小行列式の順。延長に使う空間の基底は同じ素点で階数を保つので、交叉次元については上界となる。反対核と対称性の恒等式は標数零で確認する。

最後の二計算は体を制限し、l に関する基底 1,l での乗算行列によって階数を二倍にする。対角型の二文字と両側の延長は有理関数体で計算し、特殊化に際して階数が上がらないことを使う。階数一表示の辺は有理数体上で同様に計算する。計算用の六行を選ぶ法97の消去と、選んだ六行の極大小行列式の二次倍の階数の厳密計算を分ける。

```sh
python3 - <<'PY'
from itertools import product, combinations, combinations_with_replacement, permutations
from math import prod
from flint import nmod_mat
from sympy import symbols, groebner, cancel, rem, Matrix, hessian, factor, expand
l,r,t,x,y,b,c,u=symbols('l r t x y b c u')
I=list(product(range(4), repeat=2))
J=list(product(range(4), repeat=4))
def tensor(n,diagonal=False,one=False):
    W={}
    def put(w,a):
        w=tuple(map(int,w))
        for _ in range(4):
            assert red(W.get(w,a)-a)==0
            W[w]=red(a)
            w,a=w[1:]+w[:1],a*[l,l,l**5,n][w[0]]
    if one:
        put('0013',1);put('0113',1)
        put('0022',1);put('1122',-1);put('0212',l**5)
        put('0233',1);put('1332',-l)
        put('2223',-l**2)
        return W
    if n==-1:
        put('0013',1);put('0103',-1);put('1003',1)
        put('0122',1);put('1022',-1)
        put('0202',-l**2);put('1212',l**2)
        S=[1,1];Q=[-l**2,l**2];e=l**2
    elif diagonal:
        put('0003',1);put('1113',1)
        put('0022',1);put('1122',-t*t)
        put('0202',l**2);put('1212',-l**2*t*t)
        S=[1,t];Q=[l**2,l**2*t];e=l**2*(1-t**3)
    else:
        put('0103',1);put('1013',1)
        put('0122',1);put('1022',1);put('0212',l**2)
        S=[1,0];Q=[0,l**2];e=l**2
    for i,s in enumerate(S):
        put(str(i)+'233',s);put(str(i)+'323',Q[i]);put(str(i)+'332',l**4*s)
    put('2223',e)
    return W
def cubic_test(a,p):
    ms=list(combinations_with_replacement(range(4),3))
    D=[]
    for rows in combinations(a,3):
        for cols in combinations(range(4),3):
            g=[0]*20
            for Q in permutations(cols):
                s=(-1)**sum(i>j for i,j in combinations(Q,2))
                for term in product(*[[(i,int(row[4*i+j])) for i in range(4) if row[4*i+j]] for row,j in zip(rows,Q)]):
                    w=tuple(sorted(i for i,x in term))
                    g[ms.index(w)]+=s*prod(x for i,x in term)
            D.append([v%p for v in g])
    return nmod_mat(D,p).rank()
def overlap(a,p):
    h=len(a[0])
    U=[[x if i==j else 0 for i in range(4) for x in v] for v in a for j in range(4)]
    V=[[x if i==j else 0 for x in v for i in range(4)] for v in a for j in range(4)]
    return 8*len(a)-nmod_mat(U+V,p).rank()
p=97
for n,L in [(-1,36),(1,35)]:
    f=l*l+n*l+1
    assert int(f.subs(l,L))%p==0
    def red(a):return rem(expand(a),f,l)
    def mod(a):return int(a.subs(l,L))%p
    k=l**4/r**5
    F=(k-l**4*r**2)*(l**2/r**2-l**5)-k*(r-1)/(r+1)*r**2*(l**2*r-l**5)
    assert list(groebner([cancel(F).as_numer_denom()[0],r**6+n*r**3+1,f],r,l,domain='QQ'))==[1]
    W=tensor(n)
    def w(i,j,a,b):return W.get((i,a,j,b),0)
    h=[l**2,l**2,-l,1] if n==-1 else [l**2,l**2,l,1]
    for i,j,a,d in J:
        assert red(h[i]*w(i,j,a,d)-h[j]*w(j,i,a,d))==0
    q=(l*(x*x-x*y)+b*c,u*(x*b+y*b+c*c)) if n==-1 else (-l*(x*y+y*y)+b*c,u*(-x*b+c*c))
    var=[x,y,b,c]
    for form in q:
        for a,d in I:
            assert red(sum(expand(form).coeff(var[i]*var[j])*h[i]*w(i,j,a,d) for i,j in I if i<=j))==0
    print(n,'pencil',factor(hessian(sum(q),var).det()))
    def arr(words):return nmod_mat([[mod(W.get(z,0*l)) for z in row] for row in words],p)
    A=arr([[i+j for j in I] for i in I])
    B=arr([[(i,)+j for j in product(range(4),repeat=3)] for i in range(4)])
    C=arr([[(i,a,j,d) for a,d in I] for i,j in I])
    R,s=A.rref()
    a=R.tolist()[:s]
    ranks=(s,B.rank(),overlap(a,p),overlap(B.tolist(),p),C.rank(),cubic_test(a,p))
    print(n,ranks)
    assert ranks==(6,4,4,1,8,20)
    if n==-1:
        W=tensor(n,one=True)
        A=arr([[i+j for j in I] for i in I])
        B=arr([[(i,)+j for j in product(range(4),repeat=3)] for i in range(4)])
        R,s=A.rref()
        a=R.tolist()[:s]
        test=(s,B.rank(),overlap(a,p),overlap(B.tolist(),p),cubic_test(a,p))
        assert test==(6,4,4,1,20)
        print('rank one',test)
        special=[[W.get(i+j,0) for j in I] for i in I]
# Over QQ(t), replace each entry by multiplication on basis 1,l.
W=tensor(1,True)
from functools import lru_cache
@lru_cache(None)
def mul(a):
    z=red(a)
    d,e=z.subs(l,0),z.coeff(l)
    return Matrix([[d,-e],[e,d-n*e]])
def rank(rows):
    M=Matrix.vstack(*(Matrix.hstack(*map(mul,row)) for row in rows))
    return M.to_DM().rank()
a=[[W.get(i+j,0) for j in I] for i in I]
V=[[x if h==j else 0 for h in range(4) for x in v] for v in a for j in range(4)]
V+=[[x if h==j else 0 for x in v for h in range(4)] for v in a for j in range(4)]
print('diagonal',rank(a),rank(V))

assert (rank(a),rank(V))==(12,84)
f=l*l-l+1
L=36
n=-1; mul.cache_clear()
# choose six independent rows
piv=Matrix([[mod(z+0*l) for z in row] for row in special])
B,s=nmod_mat([list(map(int,row)) for row in piv.T.tolist()],p).rref()
idx=[next(i for i,v in enumerate(row) if v) for row in B.tolist()[:s]]
rel=[special[i] for i in idx]
ms=list(combinations_with_replacement(range(4),6))
D=[]
for rows in combinations(rel,4):
    E={}
    for Q in permutations(range(4)):
        s=(-1)**sum(i>j for i,j in combinations(Q,2))
        for term in product(*[[(i,row[4*i+j]) for i in range(4) if row[4*i+j]] for row,j in zip(rows,Q)]):
            w=tuple(sorted(i for i,x in term))
            E[w]=E.get(w,0)+s*prod(x for i,x in term)
    for z in combinations_with_replacement(range(4),2):
        g=[0]*len(ms)
        for w,a in E.items():g[ms.index(tuple(sorted(w+z)))]=a
        D.append(g)
print('edge',idx,rank(D))
assert len(idx)==6 and rank(D)==112
PY
```

```text
-1 pencil -l*(-l + 8*u**3)
-1 (6, 4, 4, 1, 8, 20)
rank one (6, 4, 4, 1, 20)
1 pencil l*(l + 4*u**3)
1 (6, 4, 4, 1, 8, 20)
diagonal 12 84
edge [0, 1, 2, 6, 7, 10] 112
```
