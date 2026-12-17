# 方向の斉次式と非AS集合

[原稿](../../sections/finite_failure_volume.tex)では[巡回対合](finite-failure-cyclic.md)を
[長さ六の中心像](../../sections/walsh_center_six.tex)と比較する。
三検査の開集合に限り、固定した始点での方向の多項式は、AS点では中心像の冪、
非AS点では恒等零となる。初めに長さ12の四元Koszul複体の既知の関係を除く。
この操作後の最高外積は次数63である。

* 一点では四次中心の枠を三十五方向全てが第三検査を満たすように選ぶ。
  個々の方向で長さ12の外積と、長さ6同士の商の対合の行列式を調べる。
  一つでも非零ならASである。高次数の多項式の補間は正則性の証明にのみ必要である。
* 固定枠で第三検査が失敗する方向では、式の延長と次元が変わった商を区別する。
* 因子を調べるときは四次式のグラフ閉包に移り、中心像の方程式を原始的に取る。
  次はその局所係数の付値を長さ12の捩れと中央対合の行列式に分離する。

## 検算

下を Python 3 と python-flint で実行する。次数計算は整数、三変数の全次数4以下の
単項式の評価行列は有理数である。35点が検出するのは整な二次または四次超曲面を
台に持つ冪であり、一般の次数2752の式の補間には使えない。

```python
from math import comb,prod
from itertools import product
from flint import fmpq_mat
def b(n):return comb(n+3,3)
r=sum((-1)**(j-1)*comb(4,j)*b(12-4*j) for j in range(1,4))
e=sum((-1)**(j-1)*comb(3,j-1)*b(12-4*j) for j in range(1,4))
assert (r,e)==(b(12)-1,63)
m=b(6)-4*b(2)
u=m*e-2*b(2)
assert (m,u)==(44,2752)
print('rank, degree, pairing size, degree',r,e,m,u)
for d in (4,2):
 q,t=divmod(e-d+1,d)
 a,s=divmod(m*(d-1)-2*b(2),d)
 assert t==s==0 and d*(m*q+a)==u
 print(d,q,a,m*q+a)
D=[p for p in product(range(5),repeat=3) if sum(p)<=4]
A=fmpq_mat(len(D),len(D),[prod(x**i for x,i in zip(p,b)) for p in D for b in D])
assert A.rank()==len(D)==35
print('simplex rank',A.rank())
```

```text
rank, degree, pairing size, degree 454 63 44 2752
4 15 28 688
2 31 12 1376
simplex rank 35
```
