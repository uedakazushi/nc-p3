# 同型と軌道特殊化に共通の次数

[本文](../../sections/orbit_degree_bounds.tex)の次数は消滅式を使う全点の分離上界である。
実際の比較には軌道のグラフの消去も使える。

* 添字付きでは[指定一辺の十二次式](../../sections/edge_twelve_quotient.tex)の第一枠を動かす。s=4。
* 通常では関係の外積を動かすなら s=5。最高直線に替えれば行列次数4で済み、分離次数は 4^15 以下。
  最高直線が張る表現に同じ一行列を作用させる。忘却ファイバーの各一移動で取り直す。
* [重み付き射影](../../sections/orbit_weighted_projection.tex)では分離次数を二倍する。
  通常側の評価個数を35または25と二次式一つに減らす場合は、[通常空間の次元の内部証明](../../sections/minus_overlap_bound.tex)を使う。
* 次元別の上界を使うときは源の次数で目標への包含を検査する。同型には逆向きも検査する。
  実際の次数や安定群位数が上界に達するとは限らない。

## 二通りの整数検算

後半は本文の交叉積を直接展開する。前半は吹上げの切断空間を数える。
H を超平面の引戻し、E を例外因子、L=12H−sE とする。
tL+uH の切断は次数 n−6=12t+u の行列多項式で階数一に沿って st 次以上消えるもの。
Cauchy 公式で四行以下の分割 λ ごとに左右の Schur 表現の積が一回ずつ現れる。
各既約成分の最高重みベクトルは λ の各列長の首座小行列式の積である。
長さ j の小行列式は中心の一般点でちょうど j−1 次で消える。
実際左上成分を単位にして残りの正方ブロックの行列式を取ればよい。
従って残るのは λ の第一行が bt+u 以下のものに限り、b=12−s である。

全多項式から除く分割に (3,2,1,0) を足すと、厳密に減少する四数 (a,j,c,d) となる。
総和は n、下三数の和は st+2 以下で、逆にこの上限から a>j が従う。
各項の次元は Weyl の次元公式で差積を12で割ったものの二乗である。
下三数を順序なしで数え6で割っても、同値の項は差積で消える。
その和は単体上の次数12の多項式の和なので t,u の全次数15以下の多項式となる。
これは二項係数基底で総和を取れば直接分かる。t,u が正なら tL+uH は豊富である。
実際、吹上げは小行列式によるグラフ閉包で、二つの超平面束は H と 2H−E である。
各正整数方向への制限に Hilbert 多項式の最高項を使い、次数15の斉次部分は
(tL+uH)^15 の交叉数を 15! で割ったものと分かる。従って二方向の合計十五回の
前進差分で各混合交叉数が得られる。次を Python 3 で実行する。

```python
from math import comb
from functools import cache
from itertools import product

@cache
def size(b,t,u):
    n=12*t+u+6
    m=(12-b)*t+2
    omitted=0
    for d in range(m//3+1):
        for c in range(d+1,(m-d)//2+1):
            for j in range(c+1,m-d-c+1):
                a=n-j-c-d
                assert a>j and a>=b*t+u+4
                v=(a-j)*(a-c)*(a-d)*(j-c)*(j-d)*(c-d)
                assert v%12==0
                omitted+=(v//12)**2
    return comb(n+9,15)-omitted

for b in (8,7):
    def mixed(i,j,t=0,u=0):
        return sum((-1)**(i+j-x-y)*comb(i,x)*comb(j,y)*size(b,x+t,y+u)
                   for x,y in product(range(i+1),range(j+1)))
    vals=[mixed(i,15-i) for i in range(16)]
    assert vals[:9]==[12**i for i in range(9)]
    for i,v in enumerate(vals):
        assert 0<v<=12**i and mixed(i,15-i,1,1)==v
    print(b,vals[9:])
print(4**15)

def correction(j):
    return sum(comb(4,x)*comb(4,y)*(-1)**(j-9-x-y)
               *comb(15+j-9-x-y,15)*comb(6-x-y,3-x)
               for x in range(4) for y in range(4) if x+y<=j-9)
print([correction(j) for j in range(9,16)])
for b in (8,7):
    for i in range(16):
        a=12**i-sum(comb(i,j)*12**(i-j)*(12-b)**j*correction(j)
                    for j in range(9,i+1))
        assert a==mixed(i,15-i)
print("PASS",2*16)
```

```text
8 [5154537472, 61539876864, 728059871232, 8485395759104, 96900300668928, 1079808733741056, 11712056914870272]
7 [5120717852, 59573614224, 665664620688, 7057116073256, 70560783504072, 664841745798864, 5918862980836368]
1073741824
[20, -240, 1584, -7592, 29496, -98448, 292464]
PASS 32
```
