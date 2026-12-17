# 最大成分の二印付き有理表示

[主原稿](../../sections/walsh_ordered_pair_rationality.tex)。[二印の因子と正規化](two-mark-divisor-normalization.md)から、底の印の倍率を一つ残して四段目を解く。印の順序を指定する。一般の入力では最後の旗の直線の解は一意で、四根の選択は要らない。印を忘れた後は添字保持同型も位置の移動も別に扱う。

リポジトリ直下で以下を /tmp/walsh_pair.py に保存し、PYTHONPATH=computations python3 -P /tmp/walsh_pair.py として実行する。Python 3、SymPy、python-flint を使う。冒頭で標数53の既存の単根と核基底を使い、跡の全射を確認する。次の test は有理数の十五入力から G,Q,F,P を取り、val が位置順にテンソルを復元する。分母の消滅や主元の失敗はこの座標の適用外である。線型解の自由座標は行簡約の非主元列の昇順、二本の解基底は跡1と0の順。最後の二変数は四次元核から二行の跡を指定した後の自由座標である。

後半は標数65521で四次中心と中心商を検査する。finite_rank_recognition の Paths で最後の位置を加える方法を使い、行基本変形だけを素体の計算に替える。中心の基底と商の語基底の順番は非主元の昇順。第一の方向で商次元が合う。最後の四辺の検査では各々の四次式空間で三十五本の独立性を確認し、乗法行列の特性多項式を調べる。標数零への持ち上げに用いる下界は主原稿の Walsh 閉包への所属から従う。

```python
from verify_two_mark_monodromy import nmod_mat as mat,pencil,odd,equations
p=53
data=[[47,22,7,41],[51,52,49,19],[38,51,30,49],[31,9,24,32],[16,37,21,49],[24,35,4,7]]
q,_,blocks=pencil(p,data,24)
assert not q(24) and q.derivative()(24)
H,d=odd(blocks).nullspace()
assert d==4
H=mat([r[:4] for r in H.tolist()],p)
L=mat([[H[i,j]+H[i+3,j] for j in range(4)] for i in (0,4)],p)
print(L)
print(L.rank())
assert L.rank()==2
assert H.tolist()[-4:]==[[int(i==j) for j in range(4)] for i in range(4)]
import sympy as sy
from itertools import product
I=sy.eye(2)
J=sy.Matrix([[0,1],[-1,0]])
def plane(G,a,b):
    P=G.inv()-I
    x=(P[0,1]*b+P[1,0]*a+P[1,1])/(P[1,1]-P[0,0])
    H=sy.Matrix([[x,a],[b,1-x]])
    assert (P*H).trace()==0 and H.det()
    return H
def partner(G,H):
    V=sy.Matrix(2,2,sy.symbols('x:4'))
    U=sy.linear_eq_to_matrix(list(H*V-G*V*H),list(V))[0].nullspace()
    assert len(U)==2
    Z,N=[v.reshape(2,2) for v in U]
    if not Z.trace():Z,N=N,Z
    Z=Z/Z.trace()
    return Z,N-Z*N.trace()
def test(inputs):
    d,e,w,x,y,l,m,n,a,b,h,i,j,f,g=map(sy.Rational,inputs)
    E=sy.Matrix([[0,-d],[1,e]])
    W=sy.Matrix([[w,x],[y,(d+x*y)/w]])
    r=-sy.Matrix([[l,m],[n,1-l]])*J
    Y=(r.inv()*W*r).T
    K,L=E.inv()*W,E.inv()*Y
    A,C=plane(L,a,b),plane(K,i,j)
    Z,N=partner(L,A)
    B=Z+h*N
    D0,D1=partner(K,C)
    def blocks(D):
        u1=r*(B*A).inv().T
        v1=u1.inv()*(I-W)
        return [(A,A,(u1*A.T).T),
                (C,(I-E)*C,-D.inv()*u1*A.T*B.T),
                (B,(-A.inv().T*v1*D*C).T,-A.inv()*(I-E)*C*D),
                (D,v1*D,-C.inv()*A*B)]
    z=sy.symbols('z:32')
    def eq(V,z,order):
        data=[]
        for k,(P,Q,H) in enumerate(V):
            row=[sy.diag(0,P)]
            for i in range(2):
                u=8*k+4*i
                row.append(sy.Matrix.vstack(sy.Matrix([[0,*Q[i,:]]]),
                    H[:,i].row_join(sy.Matrix(2,2,z[u:u+4]))))
            data.append(row)
        if order<0:return data
        A0,C0,B0,D0=data
        def comm(U,V):
            return {(i,j):X*Y-Y*X for i,X in enumerate(U) for j,Y in enumerate(V)}
        S,T=comm(A0,B0),comm(C0,D0)
        return sy.Matrix([S[a,c][b,d]+T[b,d][a,c] for a,b,c,d in product(range(3),repeat=4)
                    if sum(t!=0 for t in (a,b,c,d))==order])
    def odd(D):
        return sy.linear_eq_to_matrix(eq(blocks(D),z,3),z)[0]
    def det(D):
        return odd(D).det(method='domain-ge')/D.det()**2
    F=det(D0)
    vals=[det(D0+k*D1)/F for k in range(1,5)]
    t=sy.Symbol('t')
    poly=sy.interpolate([(0,1)]+list(enumerate(vals,1)),t).expand()
    slope=poly.coeff(t,1)/4
    assert (poly-(1+slope*t)**4).expand()==0 and slope
    D=D0-D1/slope
    V=blocks(D)
    H=sy.Matrix.hstack(*odd(D).nullspace())
    assert H.cols==4
    R=sy.Matrix.vstack(H[0,:]+H[3,:],H[4,:]+H[7,:])
    piv=list(R.rref()[1])
    assert len(piv)==2
    free=[k for k in range(4) if k not in piv]
    v=sy.zeros(4,1)
    v[free[0]],v[free[1]]=f,g
    v[piv[0]],v[piv[1]]=R[:,piv].inv()*(sy.Matrix([1,0])-R*v)
    Z=H*v
    def act(c,h):
        return [(A*c,P*c,Q*c*h) if k==0 else
                (A,P,Q*c*h) if k==1 else
                (A,P/(c*h),Q/c) if k==2 else (A,P/h,Q*c)
                for k,(A,P,Q) in enumerate(V)]
    O=[0]*32
    U=eq(V,O,4)
    V2=eq(act(sy.Integer(2),sy.Integer(1)),O,4)-U
    V1=U-V2
    R,d=sy.Matrix.hstack(V1,V2,eq(V,Z,4)-U).rref()
    assert d==(0,1)
    alpha,beta=R[0,2],R[1,2]
    assert alpha*beta
    c,h=beta/alpha,-1/alpha
    V=act(c,h)
    Z=[q*[c*h,h,1/c,1][k//8] for k,q in enumerate(Z)]
    for k in range(5):
        assert eq(V,Z,k).is_zero_matrix
    print('rational',-1/slope,'rank',32-H.cols,'all 81 equations')
    return eq(V,Z,-1)
G,Q,F,P=test([2,4,2,1,3,1,1,1,2,3,1,2,1,3,4])
def val(a,b,c,d):
    if min(a,b,c,d)>=0:
        return (G[a]*F[c])[b,d]+(Q[b]*P[d])[a,c]
    if min(a,c)==-1 and min(b,d)==-1:return 0
    if a==c==-1:return int(b==d)
    if b==d==-1:return int(a==c)
    if a<0:return F[c][b,d]
    if b<0:return P[d][a,c]
    if c<0:return G[a][b,d]
    return Q[b][a,c]
T=sy.Matrix(16,16,[val(*v) for v in product(range(-1,3),repeat=4)])
import finite_rank_recognition as fr
from flint import nmod,nmod_mat
p=65521
def mod(x):
    a,b=x.as_numer_denom()
    return nmod(int(a),p)/int(b)
edges=[]
for pos in range(4):
    assert T.reshape(4,64).rank()==4
    basis=T.columnspace()
    assert len(basis)==6
    edge=[{i:mod(x) for i,x in enumerate(v) if x} for v in basis]
    edges.append(edge)
    T=sy.Matrix(16,16,[T[64*(i%4)+i//4] for i in range(256)])
def reduce173(rows,size):
    rows=list(rows)
    M=nmod_mat(len(rows),size,p)
    for i,r in enumerate(rows):
        for j,x in r.items():
            M[i,j]=x
    R,d=M.rref()
    piv=[next(j for j in range(size) if R[i,j]) for i in range(d)]
    free=[j for j in range(size) if j not in piv]
    out={j:{k:fr.ONE} for k,j in enumerate(free)}
    for i,j in enumerate(piv):
        out[j]={k:-R[i,h] for k,h in enumerate(free) if R[i,h]}
    return free,out
fr.reduction=reduce173
fr.ONE=nmod(1,p)
P=fr.Paths(edges)
for i,n in enumerate([4,10,20,35,56],1):
    assert P.check(i,n)
C=P.center()
assert len(C)==5
print('degree 5 OK, center',len(C))
sizes=[sum(sum(a)==i for a in product(range(4),repeat=4)) for i in range(14)]
for direction in fr.directions():
    equations=[[] for _ in range(4)]
    for i,j in product(range(4),repeat=2):
        r=C[j+1][i].copy()
        fr.add(r,C[0][i],-direction[j])
        equations[i].append(r)
    R=fr.Paths(edges,equations)
    if all(R.check(i,sizes[i]) for i in range(1,14)):
        print('four cuts',direction,sizes)
        break
else: raise AssertionError
from itertools import combinations,combinations_with_replacement,permutations
cols={a:i for i,a in enumerate(combinations_with_replacement(range(4),4))}
def lin(l):
    M=nmod_mat(20,35,p)
    for i,u in enumerate(combinations_with_replacement(range(4),3)):
        for j in range(4):M[i,cols[tuple(sorted(u+(j,)))]]=l[j]
    return M
for edge in edges:
    rows=lin([1]*4).tolist()
    for four in combinations(edge,4):
        row=[0]*35
        for perm in permutations(range(4)):
            sign=(-1)**sum(i>j for i,j in combinations(perm,2))
            for v in product(range(4),repeat=4):
                h=sign
                for i in range(4):h*=four[i].get(4*v[i]+perm[i],0)
                row[cols[tuple(sorted(v))]]+=h
        rows.append(row)
    S=lin(range(4))*nmod_mat(rows,p).inv()
    f=nmod_mat([r[:20] for r in S.tolist()],p).charpoly()
    assert f.gcd(f.derivative()).degree()==0
print('four reduced edges')
```

```text
53 quartic x^4 + 44*x^3 + 6*x^2 + 17*x + 34 degrees [1, 1, 2]
[47, 51,  6, 32]
[30, 38, 35, 17]
2
rational -129229/44427 rank 28 all 81 equations
degree 5 OK, center 5
four cuts (0, 0, 0, 0) [1, 4, 10, 20, 31, 40, 44, 40, 31, 20, 10, 4, 1, 0]
four reduced edges
```
