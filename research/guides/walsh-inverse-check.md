# 反対階数16の Walsh 表示

[逆テンソルによる証明](../../sections/walsh_invertible_orbits.tex)の有限部分を検算する。Python 3 と SymPy で以下を実行し四行とも OK を確認する。

1. 正則条件から零位置は部分置換で、非対角の往復はない。零が三つの場合は全対角か三巡回だけで、前者は反対階数12、後者は例外点となる。従って単項の場合には零が二つまでの全配置の整数 Smith 計算で十分である。同時置換で同じ型の配置も省かず調べる。全列数12のうち単因子1の十個を除いて比較する。
2. 反対切断の逆転置を隣接切断に組み替え、関係平面への制限を両方向で検算する。ここだけは五つの例に対する有理数と平方根を用いた整合性検査である。全域の証明は行列式の対数微分による。二点ずつに分かれる場合の随伴積では変数 t の恒等式を検算する。各ブロックで平方根の相対符号を変える操作は二固有値の交換にしか影響しない。
3. 色が三つとも一致する例外点では元の四位置配列から直接二番目の積を作る。ガウス整数上で十六基底の全256対について積、交換子と二つの積の比を検査し、二元体上で D の多項式を確認する。個別の群元を列挙する必要はない。群の復元には二つの因子の基底性と、平方および交換関係による生成表示を使う。

```sh
python3 - <<'PY'
from itertools import product, permutations, combinations
from sympy import Matrix, ZZ, Rational, zeros, eye, I, symbols, expand, sqrt, simplify
from sympy.matrices.normalforms import smith_normal_form

E=range(4)
J=range(3)
classes={}
for n in range(3):
    for rows,cols in product(combinations(J,n),permutations(J,n)):
        Z=set(zip(rows,cols))
        if any((j,i) in Z for i,j in Z if i!=j):
            continue
        rep=min(tuple(sorted(10*p[i]+p[j] for i,j in Z)) for p in permutations(J))
        words=[(i,i^b,i^b^e,i^e) for i,b,e in product(E,J,J) if (b,e) not in Z]
        Q=Matrix([[int(w[p]==j) for p,j in product(E,(1,2,3))] for w in words])
        D=smith_normal_form(Q-Matrix.ones(Q.rows,1)*Q[0,:],domain=ZZ)
        diag=tuple(abs(q) for q in D.diagonal())
        assert len(diag)==12 and diag[:10]==(1,)*10
        assert classes.setdefault(rep,diag[10:])==diag[10:]
assert classes=={():(2,2),(1,):(2,2),(0,):(2,0),(0,12):(2,0),
                 (0,11):(0,0),(1,12):(2,4)}
print("all six support types OK")

def tensor(m):
    W=zeros(16)
    for i,b,e in product(E,J,J):
        j,k,l=i^b,i^b^e,i^e
        W[4*i+k,4*j+l]=(-1)**((i>>1)*((b^e)&1))*m[b,e]
    return W

def adjacent(W,p):
    A=zeros(16)
    for i,j,k,l in product(E,repeat=4):
        a,b,c,d=([i,j,k,l]*2)[p:p+4]
        A[4*a+b,4*c+d]=W[4*i+k,4*j+l]
    return A

for u in [(2,3,5),(0,2,-2),(1,1,1),(1,1,3),(1,-2,3)]:
    u=list(map(Rational,u))
    F=-sum(u[i]*u[(i+1)%3] for i in J)
    assert F not in (0,1)
    N=Matrix.diag(*[(v-sum(u))/2 for v in u])
    for i in J:
        j,k=(i+1)%3,(i+2)%3
        N[i,j]=(u[k]-1)/2
        N[j,i]=N[i,j]+1
    m=Matrix(3,3,lambda i,j:sqrt((-1)**((int(i)^int(j)).bit_count())*N[i,j]))
    W=tensor(m)
    U=W.inv(method="DM").T
    for p in (0,1):
        A=adjacent(W,p)
        K=A*adjacent(U,p).T/2
        for i in J:
            r=1+N[i,i]*u[i]/F+(-1)**p*(u[(i+1)%3]-u[(i+2)%3])/2
            M=A[:,[4*j+(i^j) for j in E]]
            assert M.rank()==2 and ((K-r*eye(16))*M).applyfunc(simplify)==zeros(16,4)
print("both inverse contractions OK")

t=symbols("t",nonzero=True)
X=Matrix([[0,1],[1,0]])
for M,q in [(sqrt(t/2)*Matrix([[1,I],[I,1]]),t),(I/sqrt(2)*Matrix([[1,I],[-I,-1]]),1)]:
    B=M*X*M.T*X
    assert simplify(B.trace())==0 and simplify(B.det()-q*q)==0
print("alternating forms on pairs OK")

W=tensor(Matrix([[1,0,1],[1,1,0],[0,I,1]]))
F=[[0,0,0,0],[0,0,1,3],[0,1,0,3],[0,3,3,2]]
labels=list(product(E,repeat=2))
P={}
G={}
for h,x in labels:
    M=zeros(4)
    for i in E:
        M[i,i^h]=I**(F[h][i]+2*(x&i).bit_count())
    P[h,x]=M
    JX=Matrix(4,4,lambda j,l:M[int(j)^3,int(l)^3])
    G[h,x]=M.trace()*eye(4)-(W*JX.reshape(16,1)).reshape(4,4)
assert G[0,0]==eye(4)
beta=Matrix([[0,0,1,0],[0,0,0,1],[1,0,0,0],[0,1,0,0]])
C=Matrix([[0,1,0,1],[1,0,1,1],[0,1,0,0],[1,1,0,0]])
D=beta*C
assert (D*D+D+eye(4))%2==zeros(4)
def bits(x):
    h,j=x
    return Matrix([h&1,h>>1,j&1,j>>1])
for x,y in product(labels,repeat=2):
    z=tuple(a^b for a,b in zip(x,y))
    M=P[x]*P[y]
    q=M[0,z[0]]
    assert q!=0 and M==q*P[z]
    assert M==(-1)**(bits(x).dot(beta*bits(y)))*P[y]*P[x]
    assert G[x]*G[y]==(-1)**(bits(x).dot(C*bits(y)))*q*G[z]
print("all 256 pairs from the original tensor OK")
PY
```
