# 一移動の固定曲線と横断切断

[原稿](../../sections/ordinary_transverse_cut.tex) の二文字計算。Python 3 と
SymPy 1.14 を用い、以下の Python ブロックを単独で実行する。
中央文字を指定した F から二つの隣接切断を作り、Schur 補で差し引く項の
混合係数と巡回差を計算する。六変数および核方向の増分について有理数体上の
多項式恒等式を確認するため、等方方向を含む全ての特殊化に適用できる。
三行四列の符号付き小行列式は表示した核ベクトルの二倍であり、
p,q の一方が零の場合と両方非零の場合を分ければ同時消滅は原点だけである。
最後の階数八は二次曲面の接線における重なり零の例の独立検算である。
次元の評価と全基底での適用は原稿の証明を使う。

```python
from sympy import Matrix, symbols, expand, zeros, eye, kronecker_product
a,b,f,d,p,q=symbols('a b f d p q')
F=[Matrix([[a,b+p],[b-p,-a]]),Matrix([[f,d+q],[d-q,-f]])]
E=[(0,0),(0,1),(1,0),(1,1)]
X=Matrix([[F[i][k,j] for i,j in E] for k in range(2)])
Y=Matrix([[F[j][i,k] for i,j in E] for k in range(2)])
M=expand(X.T*X+Y.T*Y)
def B(Z):
    return Matrix([Z[0,1]-Z[0,2],(Z[1,1]-Z[2,2])/2,Z[3,1]-Z[3,2]])/2
def tr(Z):
    return (Z[0,3]-Z[1,2])/4
r,s,t=B(M)
assert (r,s,t)==(2*a*p+b*q+d*p,b*p+d*q,b*q-2*f*q+d*p)
assert tr(M)==a*d-b*f
A=B(M).jacobian([a,b,f,d])
h=Matrix([(-1)**i*A[:,[j for j in range(4) if j!=i]].det() for i in range(4)])
v=Matrix([-q*(p*p-q*q),-2*p*q*q,p*(p*p-q*q),2*p*p*q])
assert expand(h-2*v)==zeros(4,1) and expand(A*v)==zeros(3,1)
l=symbols('l')
a1,b1,f1,d1=Matrix([a,b,f,d])+l*v
assert expand(a1*d1-b1*f1-tr(M)-l*(p*q*(r-t)-(p*p-q*q)*s))==0
u,w=eye(2).columnspace()
D=Matrix.hstack(kronecker_product(u,w),kronecker_product(u,u)+kronecker_product(w,w))
assert Matrix.hstack(kronecker_product(eye(2),D),kronecker_product(D,eye(2))).rank()==8
print('PASS: Schur coefficients, minors, determinant variation, tangent pencil')

```

```text
PASS: Schur coefficients, minors, determinant variation, tangent pencil
```
