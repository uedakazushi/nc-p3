# 共通スカラー四積の判別式

[主原稿](../../sections/finite_scalar_discriminant.tex)。[非零重みの別証](finite-invertible-trace-span.md)で共通スカラー四積に到達したところに使う。八重根の評価を強め、核次元が八以上となる底に対し、定数項の和が非零なら次元18以下、零なら倍率の分だけさらに一つ下げる。

[参照網](manuscript-links.md)の gather(['cor:invertible-span-vanishing']) で[全辺可逆な場合の下界](finite-weight-cover.md)への依存と、底次元20の等号定理、二縮約の一般階数上界、一律の九次元下界、全許容二印の零重み定理を使わないことを照合する。

Python 3 と SymPy で有理数上の二入力を検算する。最初の入力の t=2 で明示解の二倍を代入する。行列式は行の順を固定し、二入力で複数の t を代入して四乗を確かめる。t=1 は係数多項式への代入だけに用いる。全域の公式には主原稿での単元と多重次数の議論を使う。

```python
from sympy import Matrix, eye, symbols, trace
from itertools import product
I=eye(2)
U=Matrix([[0,1],[0,0]])
V=U.T
A=B=r=I+U
C=D=I+V
def eps(G):
    return G[0,1]-G[1,0]
theta=trace(V*(U-r*U.T*r.inv()))
L=eps(B*r*A.T)
M=eps(D*r.T*C.T)
print(theta,L,M,r.det())
def detval(lam):
    g=A
    h=B.inv()*r.T
    j=lam*C
    k=-D.inv()*r
    m=-C.inv()*g*B
    i=-A.inv()*j*D
    l=lam*(B*A).T*r.inv()*D
    f=-C.T*l.T*A.inv()
    assert A*B+j*m==B*A+k.T*l.T
    assert C*D+g*i==D*C+h.T*f.T
    q=symbols('q:32')
    X,Y,Z,T=[[Matrix(2,2,q[i:i+4]) for i in (b,b+4)] for b in range(0,32,8)]
    rows=[]
    for a,b,c in product(range(2),repeat=3):
        rows.extend([
                     (A*Z[b]-Z[b]*A)[a,c]+(j*T[c])[a,b]-(l*Y[a])[c,b],
                     (C*T[c]-T[c]*C)[a,b]+(g*Z[b])[a,c]-(f*X[a])[b,c],
                     (X[a]*B-B*X[a])[b,c]+(Y[b]*m)[a,c]-(T[c]*k)[a,b],
                     (Y[b]*D-D*Y[b])[a,c]+(X[a]*i)[b,c]-(Z[c]*h)[b,a]])
    if A==B==r and lam==2:
        vec=Matrix([1,0,0,1]+[0]*8+[2,2,0,0]+[2,2,0,-2]*2+[0]*4+[2,2,0,0])
        assert Matrix(rows).jacobian(q)*vec==Matrix.zeros(32,1)
    return Matrix(rows).jacobian(q).det(method='domain-ge')/lam**8
assert (theta,L,M,r.det())==(2,1,-1,1)
for t in (1,-1,2,3):
    val=detval(t)
    assert val==((1-t)*theta**2-t**2*L*M/r.det())**4
    print(t,val)
A=I+U
B=2*I+U
C=3*I+V
D=I+V
r=Matrix([[2,1],[3,4]])
theta=trace(V*(U-r*U.T*r.inv()))
L=eps(B*r*A.T)
M=eps(D*r.T*C.T)
for t in (-1,2,5):
    q=(1-t)*theta**2+2*t*theta-t**2*L*M/r.det()
    assert detval(t)==q**4*(A.det()*B.det()*C.det()*D.det())**2
print('second input OK')
```

```text
2 1 -1 1
1 1
-1 6561
2 0
3 1
second input OK
```
