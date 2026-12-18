# 一位置の同型スキームの十一次判定

[主原稿](../../sections/edge_eleven.tex)。[一辺の十六次小行列式](../../sections/universal_edge_extension.tex)と同じ射影同型スキームが対象である。入力を動かす相対的な比較では従来の行列式も使える。

1. 多項式型と二次因子型は先に分ける。二次因子型では[対角枠の比較](../../sections/quadric_graph_shifts.tex)を行い、余分な符号を許さない。
2. 他の場合は[十二次式の相対比較](../../sections/edge_twelve_fiber.tex)を使用する。偏極で全位置に共通の作用がスカラーだけになるため、方向微分の差を使える。
3. 32標本の選択は射影閉包を避けるものとする。候補を与えて直接検証するには、補助行列の係数の階数16に加え、残りの式の零点と接空間を射影可逆開内で十六次小行列式と照合してもよい。特殊化の判定には[軌道閉包の分離](orbit-incidence-bounds.md)を使う。

Python 3 と SymPy で有理数上の小例を再計算する。量子多項式環の六関係の係数を辞書式で 2 から 7 とする。三枚の二行四列を横に並べ、行列式の微分は余因子から計算する。最初の16行の補助行列係数と、非対角変換を追加した最初の17行の行列式を直接検査する。この例では二つの変換の挙動だけを照合し、下の標本の全点分離は主張しない。

```python
from itertools import combinations
from random import Random
from sympy import Matrix,eye,diag,zeros
rng=Random(214)
def rand():
    return Matrix(2,12,lambda i,j:rng.randrange(-4,5))
def change(T,g):
    return Matrix.hstack(*(T[:,4*k:4*k+4]*g for k in range(3)))
def mat(T):
    M=zeros(12)
    for q,(i,j) in enumerate(combinations(range(4),2),2):
        for k in range(3):
            for f in range(2):
                M[2*q-4+f,4*k+j]+=T[f,4*k+i]
                M[2*q-4+f,4*k+i]-=q*T[f,4*k+j]
    return M
def derivative(T,Y):
    M=mat(T)
    return (M.adjugate(method='berkowitz')*mat(Y)).trace()
def gradient(T,Y):
    M=mat(T)
    assert M.det()!=0
    A=M.inv()*M.det()
    return [(A*mat(change(Y,eye(16)[:,j].reshape(4,4)))).trace() for j in range(16)]
samples=[(rand(),rand()) for i in range(32)]
basis=Matrix([gradient(T,Y) for T,Y in samples])
g=diag(1,2,3,4)
bad=eye(4); bad[1,0]=1
def col(g):
    return Matrix([
                   (mat(change(T,g)).inv()*mat(change(T,g)).det()*mat(Y)).trace()
                   for T,Y in samples])
assert basis[:16,:].det(method="domain-ge")!=0
assert col(g)==basis*(g.inv()*g.det()**3).reshape(16,1)
assert basis.row_join(col(bad))[:17,:].det(method="domain-ge")!=0
T,Y=samples[0]
assert sum(gradient(T,Y)[::5])==derivative(T,Y)
print('exact ranks 16 17; diagonal and cofactor identities OK')
```

```text
exact ranks 16 17; diagonal and cofactor identities OK
```
