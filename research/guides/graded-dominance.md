# 通常成分の支配と例外二点

[支配表](../../sections/graded_dominant_components.tex)と[局所環](../../sections/graded_exceptional_sources.tex)の有限計算。
最初は有理関数体で二つの母数変更を検算する。移動の射影倍率には常に非零な文字1を用いる。
二例外では有理数体に虚数単位を加え、各指標で両切断の核を使って軌道方向を除く。
出力は例外値、指標、接核と軌道接の次元、PSの倍率（交換対では二乗）、Sと符号反転の倍率。
指標リストの完全性と局所環の枝は mixed_flip_slice.tex と c_ore_bell_boundary.tex による。
最後の整数計算は1から24での整合性検査である。任意の位数の証明は対称群と二つの母数変換による。

```sh
PYTHONPATH=computations python3 -P - <<'PY'
from itertools import product
from sympy import Matrix,diag,zeros,eye,I,symbols,cancel,prod
a,u,v=symbols("a u v",nonzero=True)
def C(a,d):
    return Matrix([[0,I*a,-1,1],[-1,0,d,-d],[d,-d,0,1],[-1,1,I/a,0]])
def S(a):
    return [eye(4),diag(1,1,1,-I/a),eye(4),diag(I*a,-1,1,1)]
def dimap(P):
    return [diag(*P.row(j)) for j in range(4)]
def action(h):
    if h==I:
        return [3,1,2,0],Matrix([[1,1,I,1],[1,1,-I,1],[-1,1,I,-1],[-1,1,-I,-1]])
    return [3,2,1,0],Matrix([[1,1,-I,1],[1,1,I,-1],[-I,1,-I,I],[-1,-I,1,-1]])
for h in [I,1]:
    perm,P=action(h)
    B=h*h/a
    for j in (0,1):P[j,0]*=h/a
    for j in (2,3):P[j,3]*=a/h
    G=[eye(4)[:,perm]*D for D in dimap(P)]
    def coeff(a,w):
        if w.count(0)!=1 or w.count(3)!=1:return 0
        if w.count(1)==2:d=1
        elif w.count(2)==2:d=-1
        else:return 0
        return C(a,d)[w.index(0),w.index(3)]
    for w in product(range(4),repeat=4):
        y=tuple(perm[j] for j in w)
        assert cancel(coeff(a,w)*prod(P[i,j] for i,j in enumerate(w))-coeff(B,y))==0
    for e in [1,-1]:
        r,s=(v,u) if h==I else (e*v,-e*u)
        for j in range(4):
            D=G[(j+1)%4]*diag(u,1,e,v)*S(a)[j]*G[j].inv()
            E=diag(r,1,-e,s)*S(B)[j]
            assert (D*E[1,1]-E*D[1,1]).applyfunc(cancel)==zeros(4)
        c=u*v
        b=I*a*u**4
        assert cancel((I*B*r**4)-(1 if h==I else -1)*c**4/b)==0
        assert cancel(r*s-(1 if h==I else -1)*c)==0
print("two reparametrizations: 512 coefficients, 16 projective identities")
from sympy import kronecker_product
def test_normal(h):
    perm,P=action(h)
    G=[eye(4)[:,perm]*D for D in dimap(P)]
    def coeff(w):
        if w.count(0)!=1 or w.count(3)!=1:return 0
        if w.count(1)==2:d=1
        elif w.count(2)==2:d=-1
        else:return 0
        return C(h,d)[w.index(0),w.index(3)]
    W=list(product(range(4),repeat=4))
    V={w:coeff(w) for w in W}
    V={w:q for w,q in V.items() if q!=0}
    def wt(w):return w.count(0)-1,w.count(3)-1
    def cut(w,j):return (w[j]*4+w[j+1],w[j+2]*4+w[(j+3)%4])
    equation=[]
    for j in [0,1]:
        M=zeros(16)
        for w,q in V.items():M[cut(w,j)]=q
        L=Matrix.hstack(*M.T.nullspace()).T
        R=Matrix.hstack(*M.nullspace())
        assert L.rows==R.cols==10
        equation.append(kronecker_product(L,R.T))
    for m in ([(0,0),(-1,0),(-1,2),(0,2),(1,1),(0,-1),(2,-1),(2,0)] if h==I else [(0,0),(1,-1),(-1,1)]):
        words=[w for w in W if wt(w)==m]
        Q=Matrix.vstack(*(equation[j][:,[16*r+c for r,c in (cut(w,j) for w in words)]] for j in range(2)))
        K=Matrix.hstack(*Q.nullspace())
        O=zeros(len(words),64)
        for w,q in V.items():
            for j in range(4):
                for i in range(4):
                    y=w[:j]+(i,)+w[j+1:]
                    if wt(y)==m:O[words.index(y),16*j+4*i+w[j]]+=q
        O=Matrix.hstack(*O.columnspace()) if O.rank() else zeros(len(words),0)
        assert K.cols==O.cols+1 and (Q*O).applyfunc(cancel)==zeros(Q.rows,O.cols)
        F=O.row_join(K)
        U=F[:,list(F.rref()[1])]
        g=U[:,-1]
        def eigen(perm,P,Sseq):
            def shift(w):
                y=tuple(perm[j] for j in w[-1:]+w[:-1])
                factor=-prod(Sseq[i][j,j]*P[(i+1)%4,j] for i,j in enumerate(w))
                return y,factor
            p=1 if m[0]==m[1] or perm[0]==0 else 2
            L=zeros(len(words))
            for i,w in enumerate(words):
                y,f=shift(w)
                if p==2:
                    y,r=shift(y)
                    f*=r
                L[words.index(y),i]=f
            idx=list(U.T.rref()[1])
            t=(U[idx,:].inv()*(L*g)[idx,:])[-1]
            assert Q*(L*g)==zeros(Q.rows,1) or (Q*L*g).applyfunc(cancel)==zeros(Q.rows,1)
            return cancel(t)
        Ps=eigen(perm,P,S(h))
        t=eigen(list(range(4)),Matrix.ones(4,4),S(h))
        Qs=eigen(list(range(4)),Matrix([[1,1,-1,1]]*4),S(h))
        print(h,m,K.cols,O.cols,Ps,t,cancel(Qs/t))
test_normal(1)
test_normal(I)
from math import gcd
from itertools import combinations_with_replacement
assert 7+1+1+2*3+2*8==31
for n in range(1,25):
    B=(n**3+6*n**2+3*n*gcd(n,2)+8*n+6*gcd(n,4))//24
    assert B==sum(sum(q)%n==0 for q in combinations_with_replacement(range(n),4))
    data=set(product(range(n),range(n),[-1,1])) if n%2==0 else set()
    num=0
    ends={}
    while data:
        b,c,e=next(iter(data))
        A=(b,c,e)
        O={A,((4*c-b)%n,c,-e),((4*c-b+n//2)%n,(c+n//2)%n,-e),
           ((b+n//2)%n,(c+n//2)%n,e)}
        assert len(O)==4 and O<=data
        data-=O
        if n%4==0:
            m=sum((b-2*c+n//4)%n==0 for b,c,e in O)
            assert m in (0,2)
            if m:ends[num]=2*m
        num+=1
    assert num==(n%2==0)*n*n//2
    assert sum(ends.values())==(n%4==0)*4*n
    count=B+n//2+1+1+(n%2==0)+3+num+2*n+2*n*(1+2*(n%3==0))+16*(n%4==0)
    if n in (1,2,4):print(n,count)
PY
```

出力

```text
two reparametrizations: 512 coefficients, 16 projective identities
1 (0, 0) 20 19 -1 1 1
1 (1, -1) 5 4 -1 -I -1
1 (-1, 1) 5 4 -1 -I -1
I (0, 0) 20 19 -1 1 1
I (-1, 0) 9 8 1 -1 1
I (-1, 2) 1 0 1 -1 1
I (0, 2) 1 0 1 1 1
I (1, 1) 1 0 1 -1 1
I (0, -1) 9 8 1 -1 1
I (2, -1) 1 0 1 -1 1
I (2, 0) 1 0 1 1 1
1 10
2 20
4 58
```

[準多項式](../../sections/graded_spectrum_count.tex)の各係数を求めるには、指標核の交叉ごとに固定中山行列の通常スキームを分解する。最高項だけは量子交換関係を直接使う。
