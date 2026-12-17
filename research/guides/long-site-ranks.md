# 長さ三の印の階数評価

[有限非対称成分の一般被約性](../../sections/finite_generic_reduced.tex)の係数検査。
標数零。t は 0,1,−1 を除く任意の値。単元の確認は有理関数の分子と分母の両方に行う。
行・列の番号は 0 始まり。rref は小行列の選択にだけ使い、選んだ行列式を別に検査する。
中央の二つの特殊化では分子の最大公約数を使うため、各点で少なくとも一方が使える。

非零位置の連結成分を分け、X で最初の二座標を消し、Y では第一・第三座標を落とす。
各組から少なくとも一本の一次式が残る。角では Z の零ブロックと A′, B′ の一致を検査する。
次元評価と例外集合の処理は本文を参照。既存の Singular による階数イデアルの検算も保持する。
下の検査はその計算を呼び出さずに全域の上界を証明するためのもの。

次のコードを /tmp/ranks.py として保存し、リポジトリ直下で
PYTHONPATH=computations python3 -P /tmp/ranks.py を実行する。assert を有効にする。

```python
from verify_long_site_uniform import inputs,t,a,s,unit,zero,pairs,middle
from verify_long_site_sides import blocks,keep,weights
from verify_long_site_corner import chart
M,D,R,F,G=inputs()
weights(M)
def nonsing(v,basis):
    unit(s.Matrix(v).jacobian(basis).det())
for side in pairs:
    C=list(blocks(keep(M,side)))
    assert len(C)==6
    for c in C:
        H=s.Matrix(list(c)).jacobian([a[j] for j in side])
        unit(H[H.T.rref()[1],:].det())
for i,j in [(0,0),(0,1),(1,0),(1,1)]:
    side=pairs[i]+pairs[2+j]
    u,v,w,z=basis=[a[h] for h in side]
    C={c.shape:c for c in blocks(keep(M,side))}
    assert set(C)=={(1,4),(4,1),(6,4),(4,6)}
    for k in [(1,4),(4,1)]:nonsing(list(C[k]),basis)
    X,Y=C[6,4],C[4,6]
    p,q,r,b,c=[
        (0,3,2,1,5),(0,2,1,3,5),
        (0,2,1,5,3),(0,3,2,5,1)
    ][2*i+j]
    # First two columns are the fixed row plane in adapted coordinates.
    if i==0:
        X[:,2]=X[:,2]-X[:,1]
        X.col_swap(0,1)
    zero(X.extract([p,q],[1,2,3]))
    nonsing([X[p,0],X[q,0]],[u,v])
    zero(X.extract([r,4],[2,3]))
    nonsing([X[r,1],X[4,1]],[w,z])
    l,m,L,N=[
        (u,w-(t+1)*z,t*u-v,w-z),
        (t*u-(t+1)*v,w-(t+1)*z,u-v,w-z),
        (t*v+u,w,(t-1)*v+u,t*z-w),
        (u-v,w,u,t*z-w)
    ][2*i+j]
    nonsing([l,L],[u,v])
    nonsing([m,N],[w,z])
    k=2 if i==1 and j==0 else 3
    zero(X.extract([b],[k]))
    zero(X.extract([c],[5-k]))
    unit(X[b,5-k]/m)
    unit(X[c,k]/l)
    B,H,P,Q=[
        (0,3,2,1),(0,3,1,2),(0,1,2,3),(2,0,1,3)
    ][2*i+j]
    k=0 if i else 2
    zero(Y.extract([B],[h for h in range(6) if h!=k]))
    zero(Y.extract([H],[h for h in range(6) if h!=2-k]))
    unit(Y[B,k]/L)
    unit(Y[H,2-k]/N)
    U,V=Y.extract([P,Q],[1,3,4,5]).tolist()
    lam=(2*u if i==0 else 2*(t*v+u))
    zero(s.Matrix(U)-s.Matrix([U[0],U[0],t**2*U[0]/2,t**2*U[0]/2+lam]))
    nonsing([U[0],lam],[u,v])
    zero(s.Matrix(V)-s.Matrix([V[0],V[1],V[2],V[2]]))
    nonsing(V[:2],[w,z])
    zero(s.Matrix([V[2]+(2*t+1)*V[0]/2]).subs(w,(t+1)*z))
    unit((V[0]-V[1])/(w-(t+1)*z))
    print('adjacent',i,j,'PASS')
polys=[]
for val in ((3,7,11),(5,17,19)):
    H=keep(M,middle).xreplace({a[i]:n for i,n in zip(middle,val)})
    delta=H.extract(H.T.rref()[1],H.rref()[1])
    assert delta.shape==(8,8)
    polys.append(s.factor(delta.det(method='domain-ge')).as_numer_denom()[0])
unit(s.gcd(*polys))
Z=chart(M,D,R,F,G)
A=Z.extract([0,1,3,4,7],[1,2,4,5])
B=Z.extract([2,5,6,8,9],[3,6,7,8,9])
assert Z.extract([0,1,3,4,7],[3,6,7,8,9]).is_zero_matrix
x,y,u,v,w,z=[a[j] for j in (3,8,7,11,4,13)]
L=u+(t-1)*v
N=L+v
H=z-w/t
zero(A-s.Matrix([[L,0,0,-x],[0,L,0,0],[0,y,H,0],[0,0,0,H],
                  [-(t+1)*v/t,0,-(t+1)*z/t**2,0]]))
C=B[1:,:]
C[:,:2]=C[:,:2]*s.Matrix([[t-1,-1],[2,1]]).inv()
zero(C-s.diag(2/t,2/t,2/t**2,2)*s.Matrix(
    [[v,0,t*N,0,0],[0,y,0,t*N,0],[z,w,0,0,0],[0,0,x,0,-w/t]]))
mid=keep(Z,[1,9,12])
T=s.zeros(10)
T[5,4]=4*a[12]*a[9]/t
T[8,1]=-T[5,4]
T[6,5]=a[1]-2*a[12]
T[9,2]=-a[1]+2*a[9]/t
zero(mid-T)
for k,I,J in [(3,[0,9],[5,7]),(8,[3,6],[2,6])]:
    X=keep(Z,[1,9,12,k])
    unit(X.extract(I,J).det()/a[k]**2)
    unit(X.extract(I+[5],J+[4]).det()/(a[k]**2*a[12]*a[9]))
print('corner and axes PASS')
```

```text
PASS: regular charts, projection, equations, translations and polar direction
adjacent 0 0 PASS
adjacent 0 1 PASS
adjacent 1 0 PASS
adjacent 1 1 PASS
PASS: six unit pivots, weights and highest forms of the polar conditions
corner and axes PASS
```
