# 位数六の二平方と残る対称な四次

[二平方](../../sections/graded_sixth_diagonal.tex)と[境界の次元評価](../../sections/graded_sixth_limits.tex)を参照。巡回表示で文字順は x,y,b,c。

## 等方直線と特異行列

有理関数体で二次の行空間を照合する。両方の行列は全特殊値で階数六である。片方は可逆な二文字切断のブロック、他方は d との反交換三式と a²,ca,ab の係数で分かる。縦に結合した行列の階数は特殊化で増えないので、分母のない表示の全点で同じ関係を与える。反対階数は一般点での値だけである。最後の二つの出力は A,B がともに特異な場合に用いる三次小行列式のイデアルである。

```sh
python3 - <<'PY'
from itertools import product
from flint import nmod_mat
from sympy import Matrix,eye
p0=97
I=list(product(range(4),repeat=2))
J=list(product(range(4),repeat=4))
def test(H,t,u,p,q):
    A=Matrix.diag(1,-1)
    W={}
    def put(w,a):
        for _ in range(4):
            assert expand(W.get(w,a)-a)==0
            W[w]=a
            w=w[1:]+w[:1]
    C=A*H.T
    B=H*A*H.T
    G=H*A.T*A.inv()
    assert (H*p-p).applyfunc(expand).is_zero_matrix and (G*q-q).applyfunc(expand).is_zero_matrix
    w=1/t+1/u
    assert expand(w-B[0,0]**2/t-B[1,1]**2/u)==0
    r=(q.T*A.inv().T*p)[0]
    assert expand(r-B[0,0]/t+B[1,1]/u)==0
    put('0000',t);put('1111',u);put('2323',w);put('2233',r)
    for i,x in enumerate('01'):
        put(x+'222',p[i]);put(x+'333',q[i])
        for k,y in enumerate('01'):
            put(x+y+'23',A[i,k]);put(x+y+'32',B[i,k]);put(x+'2'+y+'3',C[i,k])

    R=Matrix(16,16,[W.get(''.join(map(str,i)),0) for i in J])
    return R
from sympy import Integer,symbols,expand,kronecker_product as kron,groebner
g,P,Q=symbols('g P Q')
v=Matrix([1,-1])
H=Matrix([[g+1,g-1],[g-1,g+1]])/2
R=test(H,Integer(1),Integer(-1),P*v,Q*v)
a,t,b,c=Matrix([[1,1,0,0],[1,-1,0,0],[0,0,2,0],[0,0,0,2]]).tolist()
a,t,b,c=[Matrix([r])/2 for r in [a,t,b,c]]
M=Matrix.vstack(*[kron(t,r)+kron(r,t) for r in [a,b,c]],
    kron(a,a)+kron(t,t)+kron(b,c)+g*kron(c,b),
    kron(c,a)+g*kron(a,c)+P*kron(b,b),
    kron(a,b)+g*kron(b,a)+Q*kron(c,c))
print('ranks',R.to_DM().rank(),M.to_DM().rank(),R.col_join(M).to_DM().rank())
print('opposite',Matrix([[R[4*i+j,4*u+v] for j,v in I] for i,u in I]).to_DM().rank())
u,w,z,k=symbols('u w z k')
for s in [1,-1]:
    N=Matrix([[u,w,1,0],[z,k,0,0],[0,0,u,z],[0,s,w,k]])
    print(list(groebner(list(N.adjugate()),u,w,z,k,domain='QQ')))
PY
```

```text
ranks 6 6 6
opposite 12
[u**2, k*u*w - w**2*z + z, u*z, z**2, k*z, k**2]
[u**2, k*u*w - w**2*z - z, u*z, z**2, k*z, k**2]
```

## 三つの有限辺

有理数体上で代表を一つずつ構成し、既存の全次数判定で所属成分を調べる。各行は所属、隣接階数、三次元数、反対階数である。特殊点が通過したことから一般点の存在を知り、ほかの成分に入らないことと有限辺の開性を使う。全特殊値の所属を三例から推定しない。

```sh
PYTHONPATH=computations python3 - <<'PY'
from itertools import product
from flint import nmod_mat
from sympy import Matrix,eye
p0=97
I=list(product(range(4),repeat=2))
J=list(product(range(4),repeat=4))
def test(H,t,u,p,q):
    A=eye(2)
    W={}
    def put(w,a):
        for _ in range(4):
            assert W.get(w,a)==a
            W[w]=a
            w=w[1:]+w[:1]
    C=A*H.T
    B=H*A*H.T
    G=H*A.T*A.inv()
    assert H*p==p and G*q==q
    w=1/t+1/u
    assert w==B[0,0]**2/t+B[1,1]**2/u
    r=(q.T*A.inv().T*p)[0]
    assert r==B[0,0]/t+B[1,1]/u
    put('0000',t);put('1111',u);put('2323',w);put('2233',r)
    for i,x in enumerate('01'):
        put(x+'222',p[i]);put(x+'333',q[i])
        for k,y in enumerate('01'):
            put(x+y+'23',A[i,k]);put(x+y+'32',B[i,k]);put(x+'2'+y+'3',C[i,k])

    R=Matrix(16,16,[W.get(''.join(map(str,i)),0) for i in J])
    print("sample",recognize(R),R.rank(),64-kron(R,eye(4)).col_join(kron(eye(4),R)).to_DM().rank(),Matrix([[R[4*i+j,4*u+v] for j,v in I] for i,u in I]).rank())
from sympy import kronecker_product as kron,Rational as F
from finite_rank_recognition import recognize
v=Matrix([1,2])
for H,q in [(eye(2),Matrix([2,F(-1,4)])),(2*v*v.T/5-eye(2),3*v/10)]:
    test(H,F(1),F(2),v,q)
H=Matrix([[2,F(-1,2)],[F(2,9),F(8,9)]])
g,j=(H*H.T).diagonal()
u=-(j*j-1)/(g*g-1)
test(H,F(1),u,v,v*(g+j/u)/5)
PY
```

```text
sample ['B'] 6 20 6
sample ['B'] 6 20 8
sample ['W'] 6 20 16
```
