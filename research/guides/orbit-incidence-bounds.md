# 点条件による軌道の分離次数

[主原稿](../../sections/orbit_incidence_bounds.tex)。[第一の交叉計算](orbit-degree-bounds.md)の続き。通常表示は最高直線の対角四次式、添字付きでは第一評価の四次小行列式を使う。同じ斉次次数の係数写像を比較するなら、二つの源のうち大きい方の上界まで引き上げればよい。各側とも安定群で割るのは射影する前の像の次数に対してである。

- 通常側では非零四次式が定める因子は非被約でも正則埋込みである。零多項式の場合だけSegre全体を吹き上げる。
- 添字付きでは線型包上で線型式の制限が全射の有限部分を使う。二重消滅は七次と八次の小行列式のイデアルへの所属で調べる。接方向の場合も台だけでの消滅には置き換えない。
- 第二の中心は余次元四で、第一の例外因子からの法直線の符号を含める。射影束の押出しの逆Chern類は第一因子で接束三コピーを用いる。

以下は Python 3 標準ライブラリで行う整数演算。逆Chern類の係数と総和の順序を変えて検算する。上界の最適性は主張しない。

```python
from math import comb as C
def seg(a,b):
    return sum(C(4,i)*C(4,j)*(-1)**(a+b-i-j)*C(15+a+b-i-j,15)*C(a+b-i-j,a-i)
               for i in range(a+1) for j in range(b+1))
def ordinary(j):
    return 4*sum(C(15-j,k)*(-4)**r*seg(3-k,2-(15-j-k)-r)
                 for k in range(16-j) for r in range(j-9))
def edge(j):
    return sum(C(15-j,k)*12**k*4**(15-j-k)*(-1)**(3-k)*C(14-k,3-k)
               for k in range(min(15-j,3)+1))
def value(m,s,f):
    return sum(C(15,j)*s**j*f(j) for j in range(m,16))
print([ordinary(j) for j in range(10,16)])
print(4**15-value(10,1,lambda j:4**(15-j)*ordinary(j)))
print([edge(j) for j in range(4,16)])
print(value(4,1,edge),value(4,2,edge))
print([11712056914870272-n*value(4,2,edge) for n in range(1,5)])
def rankone(j):
    return sum(C(15-j,k)*seg(3-k,3-(15-j-k)) for k in range(16-j))
print([rankone(j) for j in range(9,16)])
def restriction(b,s):
    return b**15-value(9,s,lambda j:b**(15-j)*rankone(j))
print(restriction(4,1),restriction(4,2),restriction(12,4))
def mixed(d,b,s):
    return b**d-sum(C(d,j)*b**(d-j)*s**j*rankone(j) for j in range(9,d+1))
print([mixed(d,4,2) for d in range(16)])
# Independent integration by adding the two factors one at a time.
def parts(n,r):
    if n<0: return 0
    return (-1)**n*C(n+r-1,r-1) if r>0 else int(n==0)
def int_surface(j):
    return 4*sum(C(4,i)*C(4,k)*(-4)**l*parts(j-10-i-k-l,16)*C(5-i-k-l,3-i)
                 for i in range(4) for k in range(3) for l in range(3-k))
assert all(int_surface(j)==ordinary(j) for j in range(10,16))
def outer(a):
    # Sum the contributions of all powers of the second exceptional divisor.
    return sum(C(15,j)*a**j*C(15-j,k)*12**k*4**(15-j-k)*parts(3-k,12)
               for k in range(4) for j in range(4,16-k))
assert outer(2)==110585616269312==value(4,2,edge)
assert restriction(12,4)-4*outer(2)>12**14
assert max(mixed(d,4,2) for d in range(16))==78118912
assert 4**15-sum(C(15,j)*4**(15-j)*int_surface(j) for j in range(10,16))==1054674400
```

```text
[40, -544, 4000, -21008, 88112, -313376]
1054674400
[3040870400, 373293056, 31981568, -262144, -802816, -163840, -4096, 8192, 2624, -64, -520, -364]
5424181915036 110585616269312
[11601471298600960, 11490885682331648, 11380300066062336, 11269714449793024]
[20, -240, 1584, -7592, 29496, -98448, 292464]
1025376720 78118912 11712056914870272
[1, 4, 16, 64, 256, 1024, 4096, 16384, 65536, 251904, 884736, 2752512, 7503872, 18022400, 39059456, 78118912]
```
