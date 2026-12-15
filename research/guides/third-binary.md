# 位数三で固有値一の重複度が二の場合

[二変数形式の非退化部](../../sections/graded_third_binary.tex)、[退化部と単冪の扱い](../../sections/graded_third_boundary.tex)を参照。文字順は x,y,b,c。三乗で恒等となる半単純部分の逆で捩った後に計算する。

## 非退化部

両行列が特異な場合、A の xy 係数を一にした後、B の yx 係数は ±1。四行列の余因子の生成イデアルを有理数体で両符号について計算する。次に四族を有理関数体で検算する。第一行は X の第一成分が非零の稠密開集合を使う。射影直線上の線型条件の定階数性と、四族の特異な極限への延長は本文で扱う。切断の階数二を可逆部分行列からの復元で確認する。

```sh
python3 - <<'PY'
from sympy import Matrix, symbols, eye, cancel, factor, groebner
from itertools import product
u,v,z,j,h,a,d,t,P,Q=symbols('u v z j h a d t P Q')
def eq(X,Y):
    assert (X-Y).applyfunc(cancel).is_zero_matrix
for s in [-1,1]:
    M=Matrix([[u,v,0,0],[z,j,-1,0],[0,0,-u,-z],[-s,0,-v,-j]])
    G=groebner(list(M.adjugate()),u,v,z,j,domain='QQ')
    print('singular',s,list(G))
    assert all(G.reduce(r)[1]==0 for r in [v,z,u*j])
def verify(A,H,p,q):
    C=A*H.T
    B=-H*A*H.T
    G=H*A.T*A.inv()
    eq(H*p,-p);eq(G*q,q)
    r=(q.T*A.inv().T*p)[0]
    assert cancel(r)==0
    w=(A[0,1]**2-A[1,0]**2)/t
    U=Matrix([[A[0,1],B[0,1]],[A[1,0],B[1,0]]])
    eq(U.T*Matrix.diag(1/t,-1/t)*U,Matrix.diag(w,-w))
    assert cancel(B[0,0])==cancel(B[1,1])==0
    X=Matrix.vstack(A.T,C.T,q.T)
    Y=Matrix.hstack(C,-A.T,p)
    L=Matrix.vstack(Y,Matrix.hstack(-B,-C.T,-p),Matrix.hstack(q.T,-q.T,Matrix([[r]])))
    eq(X*A.inv().T*Y,L)
    W={}
    def put(word,y):
        for _ in range(4):
            assert cancel(W.get(word,y)-y)==0
            W[word]=y
            word=word[1:]+word[:1];y=-y
    put('xyxy',t);put('bcbc',w);put('bbcc',r)
    for i,x in enumerate('xy'):
        put(x+'bbb',p[i]);put(x+'ccc',q[i])
        for k,y in enumerate('xy'):
            put(x+y+'bc',A[i,k]);put(x+y+'cb',B[i,k]);put(x+'b'+y+'c',C[i,k])
    for i,left in enumerate([['Ub','bU','cc'],['UU','bc','cb']]):
        right=[['Uc','cU','bb'],left][i]
        def words(seq):
            return [''.join(w) for pat in seq for w in product(*['xy' if b=='U' else b for b in pat])]
        N=Matrix([[W.get(x+y,0) for y in words(right)] for x in words(left)])
        if i==0:eq(N,L)
        else:eq(N,N[:,1:3]*Matrix.diag(1/t,-1/t)*N[1:3,:])
A=Matrix([[0,a],[d,0]])
verify(A,Matrix([[0,h],[1/h,0]]),P*Matrix([-h,1]),Q*Matrix([h*a,d]))
zero=Matrix([0,0])
for s in [-1,1]:
    p=Matrix([P,Q])
    verify(A.subs(d,a),s*eye(2),p if s==-1 else zero,p if s==1 else zero)
X=Matrix([1,z])
verify(A.subs(d,-a),Matrix([[-1-v*z,v],[-z-j*z,j]]),P*X,Q*X)
print('four families, graph and both cyclic cuts')
PY
```

```text
singular -1 [j*u, v, z]
singular 1 [j*u, v, z]
four families, graph and both cyclic cuts
```

## 退化部

単冪の極限とグラフを有理関数体で検算する。最後に h²+h+1=0 の枝で二次と三次の行列階数を求める。本文の文字倍率で t=P=Q=f=1 とし、基底 1,h で各成分を乗算行列に置き換え、有理数体上で階数を二倍にする。共役な両方の根を覆う。12,84 は二次の階数6と両側への一文字延長の階数42を与える。

```sh
python3 - <<'PY'
from itertools import product
from sympy import expand,rem,Matrix,symbols,cancel,eye
h,f,t,v,z=symbols('h f t v z')
def eq(U,V):
    assert (U-V).applyfunc(cancel).is_zero_matrix
A=Matrix([[f,1],[-1,0]])
H=Matrix([[-1,v],[0,-1]])
X=Matrix([1,0])
eq(H*A*H.T,A)
eq(A*H.T,Matrix([[v-f,-1],[1,0]]))
eq(H*A.T*A.inv()*X,X)
H=Matrix.diag(h,-1)
p=Matrix([0,1]);q=Matrix([-2*f*h/(1+h),1])
eq(H*A.T*A.inv()*q,q)
assert cancel((q.T*A.inv().T*p)[0]-f*(1-h)/(1+h))==0
R=Matrix([[1,1],[0,z]])
for M,target in [(Matrix.diag(-1,-1+v*z),Matrix([[-1,v],[0,-1]])),(Matrix.diag((1+v*z)**(-3),1+v*z),eye(2)+Matrix([[0,4*v],[0,0]]))]:
    eq((R*M*R.inv()).applyfunc(lambda a:cancel(a).subs(z,0)),target)
print('Jordan limits and graph')
W={}
def put(w,a):
    for _ in range(4):
        assert W.get(w,a)==a
        W[w]=a
        w=w[1:]+w[:1];a=-a
put('0001',1)
put('0023',1);put('0123',1);put('1023',-1)
put('0032',-h*h);put('0132',h);put('1032',-h)
put('0203',h);put('0213',-1);put('1203',-h)
put('1222',1);put('0333',2*h*h);put('1333',1)
put('2233',h*(h-1));put('2323',2)
def mul(a):
    u=rem(expand(a),h*h+h+1,h)
    c,d=u.subs(h,0),u.coeff(h)
    return Matrix([[c,-d],[d,c-d]])
def rank(rows):
    return Matrix.vstack(*(Matrix.hstack(*map(mul,row)) for row in rows)).to_DM().rank()
I=[''.join(i) for i in product('0123',repeat=2)]
a=[[W.get(i+j,0) for j in I] for i in I]
V=[[x if i==j else 0 for i in range(4) for x in row] for row in a for j in range(4)]
V+=[[x if i==j else 0 for x in row for i in range(4)] for row in a for j in range(4)]
print(rank(a),rank(V))
assert (rank(a),rank(V))==(12,84)
PY
```

```text
Jordan limits and graph
12 84
```
