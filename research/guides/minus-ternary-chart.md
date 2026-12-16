# 巡回不変な三変数切断の一般復元

[原稿](../../sections/minus_ternary_chart.tex) の命題 `prop:minus-general-recovery` の開条件を検算する。
次の Python ブロックを一ファイルに保存して Python 3、SymPy 1.14 で実行する。

対称・交代基底で曲率式を使い、純テンソル基底へ移して巡回性と切断の核を確認する。
有理数体上で左右の挿入を列に並べ、転置の核を取り、三つの平行移動を先頭に加えた行列の
左からの独立列で商の基底を指定する。切断の独立列を指定する添字は同じ行の組にも使える。
実際、切断は対称であり、その列基底は核を法とする商の基底を与える。
六つの二次式を商の最初の四変数に制限し、次数二と三の係数行列を作る。
全ての分母を明示的に可逆性検査して 1009 元体に還元する。
次数三の全射性だけを使い、有理数体および標数零での開条件を得る。
この特殊化が AS 表示から来ることも、特殊化だけで全域の上界を得ることも仮定しない。
一般切断の既約性と例外の次元の扱いは原稿の証明による。

```python
from sympy import Matrix,diag,eye,zeros,kronecker_product,symbols,expand,Poly
from itertools import product
G=Matrix([[2,1,0],[1,2,1],[0,1,1]])
V=Matrix([[1,3],[0,2],[1,-1]])
C=Matrix([[2,1,0],[1,1,0],[0,0,1]])
def pair(i,j):return [(0,0),(0,1),(1,1),(0,2),(1,2),(2,2)].index(tuple(sorted([i,j])))
A=[(1,2),(2,0),(0,1)]
E=list(product(range(3),repeat=2))
S=zeros(6)
S[:3,:3]=G; S[:3,3:5]=V;S[3:5,:3]=V.T
def cur(i,j,k,l):return S[pair(i,l),pair(j,k)]-S[pair(i,k),pair(j,l)]
for i in range(3):C[i,2]=C[2,i]=cur(*A[i],*A[2])
K=diag(1,1,2)
Z=K*C.inv()*K
D=V.T*G.inv()*V+Z[:2,:2]
S[:3,5]=Matrix([D[0,0]-C[1,1],D[0,1]+C[0,1],D[1,1]-C[0,0]])
S[5,:3]=S[:3,5].T
S[3:,3:]=S[3:,:3]*G.inv()*S[:3,3:]+Z
assert C==Matrix(3,3,lambda i,j:cur(*A[i],*A[j]))
B=zeros(6,3); B[3:,:]=K
P=zeros(9)
for i,(a,b) in enumerate(E):
 P[i,pair(a,b)]=1
 if a!=b:
    if (a,b) in A:P[i,6+A.index((a,b))]=1
    else:P[i,6+A.index((b,a))]=-1
W=P*Matrix.vstack(S.row_join(B),B.T.row_join(C))*P.T
assert all(W[3*i+j,3*k+l]==W[3*j+k,3*l+i] for (i,j),(k,l) in product(E,repeat=2))
L=Matrix.hstack(*W.nullspace())
assert L.cols==3
Tspace=Matrix.hstack(kronecker_product(L,eye(3)),kronecker_product(eye(3),L)).T.nullspace()
print('G,C',G.det(),C.det(),'B3',len(Tspace))
ids=list(W.rref()[1])
R=W.extract(ids,ids).inv()
U=Matrix.hstack(*[Matrix(27,1,lambda t,j:W[3*s+t//9,t%9]) for s in range(3)],*Tspace)
N=U[:,list(U.rref()[1])[3:]]
u=symbols('u:'+str(N.cols))
T=N*Matrix(u)
P=Matrix(3,6,lambda i,j:T[9*i+ids[j]])
Q=Matrix(3,6,lambda i,j:T[3*ids[j]+i])
quad=(P*R*P.T-Q*R*Q.T).applyfunc(expand)
forms=[quad[i,j] for i,j in E if i<=j]
assert N.cols==6 and len(Tspace)==9 and G.det()==1 and C.det()==-23
forms=[f.subs({u[-1]:0,u[-2]:0}) for f in forms];u=u[:-2]
from itertools import combinations_with_replacement as cmb
from sympy import prod
for k in range(2,4):
 def mons(n):return [prod(x) for x in cmb(u,n)]
 row=mons(k); dct={Poly(mon,*u).monoms()[0]:i for i,mon in enumerate(row)}
 p=1009
 arr=zeros(len(row),len(mons(k-2))*6)
 for j,m in enumerate(mons(k-2)):
    for s,f in enumerate(forms):
        for v,c in Poly(f*m,*u).terms():
            a,b=c.as_numer_denom()
            arr[dct[v],6*j+s]=int(a)*pow(int(b),-1,p)%p
 from sympy.polys.matrices import DomainMatrix
 from sympy import GF
 n=DomainMatrix.from_Matrix(arr).convert_to(GF(p)).rank()
 print(k,arr.shape,n)
assert n==20

```

```text
G,C 1 -23 B3 9
2 (10, 6) 6
3 (20, 24) 20
```
