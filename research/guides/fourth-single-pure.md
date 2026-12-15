# 片側純の二鎖と三重正符号の孤立八類

## 二鎖の表示

[片側純の分類](../../sections/graded_fourth_single_pure.tex)の二鎖二表示について、Q(i,√2) で第一因子を指定して規格化し、二平面の方程式と混合四関係を検査する。混合切断の後半の列は zx, tx, zy, ty の順である。

```sh
python3 - <<'PY'
from sympy import I, Matrix, diag, eye, sqrt, expand, kronecker_product as kron
from itertools import product
pairs=list(product(range(2),repeat=2))
J=Matrix([[0,1],[I,0]])
J0=Matrix([[0,1],[-1,0]])
E=kron(J0,J0)
z=(1+I)/sqrt(2)
r=(1-I)/sqrt(2)
def check(M):
    assert M.applyfunc(expand).is_zero_matrix
for d,p in [(1,1),(-1,I)]:
    a=(1+d*I)/sqrt(2)
    b=(1-d*I)/sqrt(2)
    H=Matrix([[0,1],[-d,0]])
    A=kron(J.T,H)
    L=diag(a,b,b,a)
    L[0,3]=L[2,1]=1
    G=diag(a,d*a,d*b,b)
    check(L.T*E-E*L)
    check(G+I*b*kron(J*J0,H.T*J0))
    check(G*L*G.inv()*(sqrt(2)*eye(4)-L)-eye(4))
    C=(a*z*L*E).applyfunc(expand)
    D=Matrix([[C[2*i+n,2*j+m] for j,n in pairs] for i,m in pairs])
    check(C*A.T.inv()*D-I*A)
    check(A.T.inv()*D-Matrix([[-r,0,0,0],[0,-z,p,0],
                               [0,0,-d*r,0],[-I*p,0,0,d*z]]))
print('PASS: both double chains, normalization and all mixed rows')
PY
```

```text
PASS: both double chains, normalization and all mixed rows
```

## 三重正符号と純反転四乗

[八つの通常軌道](../../sections/graded_signed_positive_pure.tex)の三行の消去を整数多項式環で行う。後半では w を (1−i)/√2 とする。これは原始八乗根なので四つの共役が全ての (w,r) に対応し、d/r の二符号を別々に取れば八表示を尽くす。三次・四次の交叉の次元上界と最後の二方向の行列の階数下界には法十七、i=4, √2=6 を使い、分母が還元可能であることと双対関係の独立性を検査する。グラフの評価小行列式は標数零で全て計算する。三次小行列式の共通零点は両側とも原点だけである。四次小行列式の初期イデアルは各変数対上の非零単項式を含むので、対応する射影スキームは零次元以下である。両対称化後の反対核は対称積を可換多項式と見る規約である。出力末尾の二列はグレブナー基底の大きさと反対階数である。

```sh
python3 - <<'PY'
import sympy as s
from itertools import product
def cyclic(data,l=-1):
 W={}
 for k,v in data.items():
    for j in range(4):
        assert W.setdefault(k,v)==v
        k=k[1:]+k[:1]
        v*=l
 return W
def cut(W,I,J):
 return s.Matrix([[W.get(i+j,0) for j in J] for i in I])
z=['20','21','22']
u=['02','12']
v=['00','01','10','11']
a,b,c,d=s.symbols('a b c d')
V=s.symbols('A:H')
def table(q=1):
 return cyclic(dict(zip('0222 1212 0022 0122 1022 1122 0002 0012 0021 0102 0112 0121 0211 1112'.split(),[1,q,a,b,c,d,*V])))
W=table()
def sc(W,I,J):
 return cut(W,I,J)-cut(W,I,z)*cut(W,z,z).inv()*cut(W,z,J)
from sympy import I,Matrix,expand,sqrt
from itertools import combinations_with_replacement
def top(d,r,w):
 u=I if d==r else 1
 data=dict(zip('0222 1212 1122 0002 0101 0011 0133 1033 0313 1303 3333'.split(),[1,1,d,1,u**2,d,u,r*u,w*u,-w*u,1]))
 W={}
 for word,b in data.items():
    for j in range(4):
        b*=(1 if word[0]=='3' else -1)
        word=word[1:]+word[0]
        assert expand(W.setdefault(word,b)-b)==0
 return W
def op(W,D):
 M=Matrix([[W.get(a+b+c+d,0)*D[int(c)]*D[int(d)] for b,d in product('0123',repeat=2)] for a,c in product('0123',repeat=2)]).applyfunc(expand)
 idx=[4*j+k for j,k in combinations_with_replacement(range(4),2)]
 for a,b in product(range(4),repeat=2):
    if M[4*a+b,:]!=M[4*b+a,:] or M[:,4*a+b]!=M[:,4*b+a]:return
 return M[idx,idx]
def relations(d,r,w):
 u=I if d==r else 1
 R=Matrix.zeros(6,16)
 R[0,0]=R[0,10]=1
 R[1,9]=1;R[1,6]=d
 R[2,2]=1;R[2,8]=-1;R[2,5]=d
 R[3,1]=u;R[3,4]=u*r;R[3,15]=1
 R[4,3]=1;R[4,12]=expand(1/w)
 R[5,7]=1;R[5,13]=w
 return R
from itertools import combinations
from flint import nmod_mat
from sympy import eye
print(sc(W,u,u))
print(sc(W,u,v).subs({a:0,b:0,c:0}))
print(-sc(W,v,v).subs({a:0,b:0,c:0,**dict.fromkeys(V[1:],0)}))
def mod(M):
    def val(x):
        y=expand(x).subs({I:4,sqrt(2):6})
        return int(y.p)*pow(int(y.q),-1,17)%17
    return nmod_mat([[val(x) if x else 0 for x in row] for row in M.tolist()],17).rank()
for dd in (I,-I):
    w=(1-I)/sqrt(2)
    R=relations(dd,I,w)
    T=top(dd,I,w)
    words=[''.join(t) for t in product('0123',repeat=2)]
    M=cut(T,words,words)
    assert M.rank()==R.rank()==M.col_join(R).rank()==6
    N=Matrix.hstack(*R.nullspace()).T
    assert mod(N)==10
    for n in [3,4]:
        D=Matrix.vstack(*[s.kronecker_product(eye(4**j),N,eye(4**(n-2-j)))
                           for j in range(n-1)])
        assert 4**n-mod(D)==(4 if n==3 else 1)
    x=s.symbols('x:4')
    P=R*s.kronecker_product(Matrix([x]),eye(4)).T
    for U in (P,R*s.kronecker_product(eye(4),Matrix([x])).T):
        cubics=[expand(U[list(j),list(k)].det()) for j in combinations(range(6),3) for k in combinations(range(4),3)]
        assert s.groebner(cubics,*x,extension=[I,sqrt(2)],order="grevlex").is_zero_dimensional
    minors=[expand(P[list(j),:].det(method='berkowitz')) for j in combinations(range(6),4)]
    G=s.groebner(minors,*x,extension=[I,sqrt(2)],order='grevlex')
    for ij in combinations(range(4),2):
        assert any(all(not t or k in ij for k,t in enumerate(f.LM(order='grevlex').exponents))
                   for f in G.polys)
    B=op(T,(1,-1,1,I))
    assert B.rank()==(8 if dd==I else 6)
    if dd==I:
        for H in B,B.T:
            for f in eye(10)[:,8],eye(10)[:,9]+(1+I)/sqrt(2)*eye(10)[:,1]:
                assert (H*f).applyfunc(expand).is_zero_matrix
        pts=[Matrix([[1,0,0,0]]),Matrix([[0,0,0,1]]),Matrix([[0,-(1+I)/sqrt(2),0,0]])]
        for m in [0,1]:
            K=[R*(s.kronecker_product(y,eye(4)) if m==0 else s.kronecker_product(eye(4),y)).T for y in pts]
            L=Matrix.vstack(*[s.kronecker_product(eye(4)[j,:],K[k+1])
                              -s.kronecker_product(eye(4)[j+1,:],K[k])
                              for k in range(2) for j in range(3)])
            assert mod(L)==16
    print('PASS',dd,len(G),B.rank())
PY
```

```text
Matrix([[-2*a + c**2, -b + c*d], [-b + c*d, d**2 + 1]])
Matrix([[0, -B + D, -C - D, -E + G], [B - C*d, E - F*d, -F + G*d, H*d + H]])
Matrix([[0, 0, 0, A*d], [0, 0, 0, 0], [0, 0, 0, 0], [A*d, 0, 0, 0]])
PASS I 18 8
PASS -I 20 6
```
