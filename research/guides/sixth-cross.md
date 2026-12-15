# 位数六の巡回四次式と反転・Walsh交叉

[本文](../../sections/graded_sixth_cross.tex)の二曲線の全点検査。共通の回転倍率を一とし、文字順を x,y,b,c とする。端点と非ASの二例以外の検査には母数 s を不定元として使う。基礎体は有理数体、その代数閉包内の全特殊値を含める。

## 証明範囲

各行列の下界 r に対して七つの整数で独立な行列の行番号と列番号を選ぶ。これらの整数による試験自体は判定に使わない。選んだ r 次小行列式を整数係数多項式として復元し、その最大公約数が零にならないところで下界を保証する。各行の成分次数の最大値を足した数を D とすれば、行列式の次数は D 以下である。整数点 0 から D までの厳密な値を前進差分で Newton 補間する。係数の整数性と階乗による整除を検査する。最大公約数が定数になった時点で他の小行列式は不要である。

正表示、負表示の順で、交代方程式の一般階数、反対核のHessian行列式を出力する。続く九行は反対切断、選択した六関係、一文字切断、三次と四次の延長、三次小行列式と四次小行列式の二次倍、二つの錐の圧縮検査である。各行は下界 r とモニック最大公約数を記す。反対方向は巡回で一致する。交代方程式は一般点での核の存在を特殊点へ移すので、一般階数だけを使う。二次関係の選択は全点で階数六を保つ。反対核は核に入る二元を直接検査して上界八を得る。

末尾で共通端点の有限認識と符号変換、例外の二値で三次小行列式の階数と三次元数を検査する。cross は反対角 H の枝で有理関数体上の厳密階数を使い、特殊化で上がらないことを使う。最後の二つのイデアルは両行列が特異な場合の検査である。

```sh
python3 - <<'PY'
from itertools import product
from sympy import Matrix,eye
I=list(product(range(4),repeat=2))
J=list(product(range(4),repeat=4))
def test(A,H,p,q):
    W={}
    def put(w,a):
        for _ in range(4):
            assert cancel(W.get(w,a)-a)==0
            W[w]=cancel(a)
            w=w[1:]+w[:1]
    C=A*H.T
    B=H*A*H.T
    G=H*A.T*A.inv()
    assert (H*p-p).applyfunc(cancel).is_zero_matrix and (G*q-q).applyfunc(cancel).is_zero_matrix
    w=sum(k*k for k in A)
    assert cancel(w-sum(k*k for k in B))==0
    r=(q.T*A.inv().T*p)[0]
    assert cancel(r-sum(a*b for a,b in zip(A,B)))==0
    put('0101',1);put('2323',w);put('2233',r)
    for i,x in enumerate('01'):
        put(x+'222',p[i]);put(x+'333',q[i])
        for k,y in enumerate('01'):
            put(x+y+'23',A[i,k]);put(x+y+'32',B[i,k]);put(x+'2'+y+'3',C[i,k])
    return Matrix(16,16,[W.get(''.join(map(str,i)),0) for i in J])
from sympy import symbols,cancel
from computations.finite_rank_recognition import alternating_system,recognize
s=symbols('s')
S=Matrix([[1,s],[1,2+s]])
from sympy import factor, hessian, expand, symbols, Poly, eye, kronecker_product as kron
from itertools import combinations, combinations_with_replacement as cwr, permutations
from math import prod
def rk(M,r):
    a=Poly(0,s)
    for v in [3,0,1,2,-1,-3,-2]:
        X=M.subs(s,v)
        rows=X.T.rref()[1]
        if len(rows)<r:continue
        cols=X[list(rows[:r]),:].rref()[1]
        m=M.extract(rows[:r],cols)
        from flint import fmpz_mat
        pol=[list(reversed(Poly(x,s).all_coeffs())) for x in m]
        assert all(x.is_Integer for f in pol for x in f)
        deg=sum(max(len(x)-1 for x in pol[k:k+r]) for k in range(0,len(pol),r))
        def val(u):
            t=[u**j for j in range(max(map(len,pol)))]
            return int(fmpz_mat(r,r,[sum(int(x)*y for x,y in zip(f,t)) for f in pol]).det())
        y=[val(u) for u in range(deg+1)]
        det=Poly(0,s)
        for k in range(deg,-1,-1):
            # use leading entry in differences of order k
            from math import comb, factorial
            c=sum((-1)**(k-j)*comb(k,j)*y[j] for j in range(k+1))//factorial(k)
            assert sum((-1)**(k-j)*comb(k,j)*y[j] for j in range(k+1))==c*factorial(k)
            det=det*Poly(s-k,s)+Poly(c,s)
        a=a.gcd(det)
        if a.degree()==0:break
    assert not a.is_zero
    print(r,factor(a.monic().as_expr()))
def minors(R,d):
    ms=list(cwr(range(4),3 if d==3 else 6))
    D=[]
    for rows in combinations(R,d):
        for cols in combinations(range(4),d):
            E={}
            for Q in permutations(cols):
                sg=(-1)**sum(i>j for i,j in combinations(Q,2))
                for term in product(*[[(i,row[i,j]) for i in range(4) if row[i,j]] for row,j in zip(rows,Q)]):
                    w=tuple(sorted(i for i,x in term))
                    E[w]=E.get(w,0)+sg*prod(x for i,x in term)
            for z in cwr(range(4),0 if d==3 else 2):
                g=[0]*len(ms)
                for w,x in E.items():g[ms.index(tuple(sorted(w+z)))]=expand(x)
                D.append(g)
    return Matrix(D)
V=symbols('x y b c')
x,y,b,c=V
for W,L,M in [(test(Matrix([[0,1],[1,0]]),eye(2),Matrix([1,1]),Matrix([s,2-s])),x+y,s*y+(2-s)*x),
              (test(Matrix([[0,1],[-1,0]]),S*Matrix.diag(1,-1)*S.inv(),S[:,0],S[:,1]),y-x,(2+s)*x-s*y)]:
    assert W.to_DM().rank()==6
    for i,j,u,v in J:assert expand(W[4*i+j,4*u+v]-W[4*u+j,4*i+v])==0
    O=Matrix([[W[4*i+j,4*u+v] for j,v in I] for i,u in I if i<=u])
    for form in [b*b-c*L,c*c-b*M]:
        assert (Matrix([[expand(form).coeff(V[i]*V[u]) for i,u in I if i<=u]])*O).applyfunc(expand).is_zero_matrix
    print('alternating',alternating_system(W)[1].rank())
    z=symbols('z')
    print('opposite',factor(hessian(b*b-c*L+z*(c*c-b*M),V).det()))
    rk(O,8)
    R=W.extract([1,2,3,4,6,7],range(16))
    rk(R,6)
    B=W.reshape(4,64)
    rk(B,4)
    rk(kron(R,eye(4)).col_join(kron(eye(4),R)),44)
    rk(kron(B,eye(4)).col_join(kron(eye(4),B)),31)
    R=[row.reshape(4,4) for row in [R[i,:] for i in range(6)]]
    rk(minors(R,3),20)
    rk(minors(R,4),64)
    def mu(f):return Matrix([list(Matrix([[f.coeff(x) for x in V]])*row) for row in R])
    for P in [[c,b,L],[b,c,M]]:
        rk(Matrix.vstack(*(Matrix.hstack(*(mu(P[i+1]) if j==a else -mu(P[i]) if j==a+1 else Matrix.zeros(6,4) for j in range(4))) for i in range(2) for a in range(3))),16)
W=test(Matrix([[0,1],[1,0]]),eye(2),Matrix([1,0]),Matrix([0,2]))
print('axes',recognize(W),recognize(W,as_only=True))
O=Matrix([[W[4*i+j,4*u+v] for j,v in I] for i,u in I if i<=u])
assert O.rank()==8
for form in [b*b-c*y,c*c-2*b*x]:
    assert (Matrix([[expand(form).coeff(V[i]*V[u]) for i,u in I if i<=u]])*O).is_zero_matrix
T=test(Matrix([[0,1],[-1,0]]),Matrix.diag(1,-1),Matrix([1,0]),Matrix([0,2]))
D=kron(Matrix.diag(1,-1,1,-1),eye(4))
assert T==D*W*D
for W,B in [(test(Matrix([[0,1],[1,0]]),eye(2),Matrix([1,1]),Matrix([1,1])),1),
            (test(Matrix([[0,1],[-1,0]]),Matrix([[1,-1],[1,1]])*Matrix.diag(1,-1)*Matrix([[1,-1],[1,1]]).inv(),Matrix([1,1]),Matrix([-1,1])),-1)]:
    R=[v.reshape(4,4) for v in W.columnspace()]
    print(B,'exception',recognize(W,as_only=True),minors(R,3).rank(),64-kron(W,eye(4)).col_join(kron(eye(4),W)).rank())
A=Matrix([[0,1],[s,0]])
W=test(A,Matrix([[0,1],[1,0]]),Matrix([1,1]),Matrix([s,s*s]))
V=kron(W,eye(4)).col_join(kron(eye(4),W))
print('cross',V.to_DM().rank())
from sympy import groebner
u,v,z,k=symbols('u v z k')
for sign in [1,-1]:
    M=Matrix([[u,v,0,0],[z,k,1,0],[0,0,u,z],[sign,0,v,k]])
    print(list(groebner(list(M.adjugate()),u,v,z,k,domain='QQ')))
PY
```

```text
alternating 44
opposite 4*z**2*(s - 1)**2
8 1
6 1
4 1
44 1
31 1
20 (s - 1)**3
64 (s - 1)**9
16 (s - 1)**3
16 (s - 1)**3
alternating 44
opposite 4*z**2
8 (s + 1)**2
6 1
4 1
44 (s + 1)**2
31 1
20 1
64 1
16 s + 1
16 s + 1
axes ['B', 'W'] True
1 exception False 17 20
-1 exception outside-X 20 22
cross 42
[k*u, v, z]
[k*u, v, z]
```
