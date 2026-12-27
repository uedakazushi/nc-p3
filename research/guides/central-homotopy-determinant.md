# 中心のホモトピーと一始点の行列式

[主原稿](../../sections/central_homotopy_determinant.tex)のホモトピーは線型方程式で取る。分子の各項で外側の二長は単調に増えるので両長6を超える項は捨てる。任意の標準下界を持つ窓での十分性は左右への伝播と自由性で証明する。30節点四次三様体型での次数64の式と[長さ6の対合](../../sections/walsh_center_six.tex)の比較には既約な中心像を使う。余次元2の特殊点では極限四次式の一意性を仮定しない。

## 四変数可換窓での独立検算

通常の可換多項式環を四頂点に展開し、四乗四つと四変数の積を順に中心元とする。中心全体は五次元より大きい。この検算は一般の四元切断の確認である。両側複体の外積基底で、語の各文字を前から抜き、抜いた文字を外積の先頭に挿入し前後の残りを左と右に掛ける。微分との反交換子は隣接する切り方で相殺し左右の語の差となる。四乗の行では対応する文字以外は出ない。従って四乗のうち一つを変数積で置換すれば、変数積から抜く文字は置換した行のものに限る。外積と方向の符号を合わせてこの四項は負、変数積を省く項は正となる。最高位置の共通符号は44が偶数なので行列式に影響しない。

Python 3 と python-flint 0.9.0 で次を実行する。全計算は整数で行う。各非零成分の行重みと列重みの和が定数なら零、変数なら対応する語の多重次数であることを確認する。全体は各文字で重み64なので、方向の変数の指数は 4n_i+n_4=64 (i=0,1,2,3) を満たす。従って単項式は17通りで、(1,1,1,t,1) 上で相異なる次数0から16になる。17値の検査は全係数の恒等式 det=(λ₄⁴−λ₀λ₁λ₂λ₃)¹⁶ を保証する。一般のWalsh点については本文の証明を使う。

```python
from flint import fmpz_mat
from itertools import product
from math import prod
def basis(n):
    return [x for x in product(range(n+1),repeat=4) if sum(x)==n]
def add(a,b):
    return tuple(x+y for x,y in zip(a,b))
def count(w):
    return tuple(w.count(i) for i in range(4))
words=[(i,)*4 for i in range(4)]+[(0,1,2,3)]
E=basis(2)
L={a:i for i,a in enumerate(basis(6))}
assert (len(E),len(L))==(10,84)
C=[{} for _ in range(5)]
for omit in range(5):
    # With the last word present its row must replace the omitted row.
    rows=[words[i if i!=omit else 4] for i in range(4)]
    for cuts in product(range(4),repeat=4):
        if sum(cuts)!=6 or any(row[c]!=i for i,(row,c) in enumerate(zip(rows,cuts))):
            continue
        a=count(sum((w[:c] for w,c in zip(rows,cuts)),()))
        b=count(sum((w[c+1:] for w,c in zip(rows,cuts)),()))
        ij=(L[a],L[b])
        C[omit][ij]=C[omit].get(ij,0)+(1 if omit==4 else -1)
N=fmpz_mat(144,144)
for i,w in enumerate(words):
    for j,e in enumerate(E):
        a=L[add(count(w),e)]
        r=84+10*i+j
        N[a,r]=N[r,a]=1
def matrix(x):
    A=fmpz_mat(N)
    for i,t in enumerate(x):
        for (a,b),v in C[i].items():
            A[a,b]+=t*v
        for j in range(10):
            r=84+10*i+j
            A[r,134+j]=A[134+j,r]=t
    return A
unit=int(matrix([0,0,0,0,1]).det())
assert abs(unit)==1
print('entries',list(map(len,C)),'unit',unit)
for x in [(1,1,1,1,1),(2,3,4,5,0),(2,2,2,2,2),(0,1,2,3,-3),(1,-2,3,4,2),(0,0,0,1,0)]:
    M=matrix(x)
    F=x[4]**4-prod(x[:4])
    assert M.det()==unit*F**16
    print(x,F,M.rank())
for d in (2,4):
    assert 64%d==0 and 64//d-15>=4//d
    assert 44*(d-1)-20+64==44*d
assert 144-15-100==29
weights=[tuple(2-v for v in a) for a in L]+[tuple(v-2 for v in add(count(w),e)) for w in words for e in E]+[tuple(2-v for v in e) for e in E]
assert [2*sum(a[j] for a in weights) for j in range(4)]==[64]*4
for i in range(5):
    B=matrix([int(h==i) for h in range(5)])-N
    for r,s in product(range(144),repeat=2):
        if N[r,s]:assert add(weights[r],weights[s])==(0,0,0,0)
        if B[r,s]:assert add(weights[r],weights[s])==count(words[i])
for t in range(17):assert matrix([1,1,1,t,1]).det()==(1-t)**16
print("17 interpolation values verified")
print('PASS')
```

```text
entries [10, 12, 12, 10, 44] unit 1
(1, 1, 1, 1, 1) 0 128
(2, 3, 4, 5, 0) -120 144
(2, 2, 2, 2, 2) 0 128
(0, 1, 2, 3, -3) 81 144
(1, -2, 3, 4, 2) 40 144
(0, 0, 0, 1, 0) 0 107
17 interpolation values verified
PASS
```
