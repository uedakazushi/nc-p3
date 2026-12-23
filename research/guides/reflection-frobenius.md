# 反転型の一印から二つの可換代数を復元する

[一印の正規形と可換代数](../../sections/marked_reflection_triples.tex)の
`lem:reflection-frobenius-net` から `prop:reflection-fourteen-witness` までを扱う。
標数零で両方の反対交換に対称な窓を、第一辺の単純な零点対とともに与える。
その印で交換子行列が可逆であることが必要である。
二つの可換代数は選んだ印に依存する。AS条件は表示を作った後で調べる。

## 有理点と微分

`requirements-symbolic.txt` の依存を使い、リポジトリ直下で実行する。

```sh
python3 computations/reflection_frobenius.py
python3 -m unittest discover -s tests -p 'test_reflection_frobenius.py'
```

先頭の出力は `B 74 60 30 44 period 2` である。
二切断の射影接次元、四位置軌道次元、一辺の軌道次元、母数を含む一辺の微分階数を示す。
基点では両側で四次の余次元と六次の余次元が20、三次交叉次元が4、二軸の交代形式の階数対が (0,0) になる。
原始整数列での四次不変式は 65521 を法として 50431 であり、二位置の跡は 35799 と 1824 に分かれる。
[一辺の微分](component-charts.md)と同様に、六列の像を法として基底変更の項と母数の項を並べる。
後者は p = 65521 で単元となる分母を確認し、母数に p を足す前後の差を p の二乗を法として求める。
p で割った剰余は微分の p での値である。四次式の根を数値で求める手順はない。

```sh
python3 computations/reflection_frobenius.py --sample
python3 computations/reflection_frobenius.py --parameters 1 1 1 2 1 1 0 1 1 1 0 0 1 1
```

この二行は同じ256項の JSON 配列を出力する。
初めの三つずつは各四次式の基本対称式 e2, e3, e4 で、一次の値は1である。
後の八値は左上を1にした三行三列の残りを行優先で並べる。
任意の入力では重みの重複・零や行列の非可逆性があればこの座標系の外である。
出力を [全次数認識](../../computations/finite_rank_recognition.py) と [同型・周期判定](indexed-comparison.md) へ渡せる。

## 印の位置と座標の復元

```sh
PYTHONPATH=computations python3 - <<'PY'
import sympy as sp
from reflection_frobenius import SAMPLE, chart, marked_triple
from finite_rank_recognition import recognize
x = chart(SAMPLE)
w = x.tensor()
a, g, h, c = marked_triple(w)
k = sp.kronecker_product(g, h)
assert k.T * a.tensor() * k == c * w
assert a.parameters() == SAMPLE
assert recognize(w) == ['B']
PY
```

`marked_triple` の入力は SymPy の有理数行列である。
四位置の順を (第一,第二,第一,第二) とし、両反対交換が実際に対称となる枠に置く。
各点の座標を (1,0,0,0) にする。任意の有理な印なら各点を第一列とする可逆行列を
`g0`、`h0` として `k0 = sp.kronecker_product(g0, h0)` を作り、`k0.T*w*k0` に適用する。
印に付随する左右の評価像は 0 始まりの行 1,2,3 と 4,8,12 から得られる。
形式の比から第二の枠の倍率が戻る。関係六平面の一致に加え、往復後の四テンソル自身の比例も上で検査している。

`local_product(types, weights)` は直積因子の型とその単位での汎関数の値を与えて作る。
整数 n は一変数を n 乗で割った代数、文字列 `'xy'` は二変数の各平方で割った代数を表す。
各長さの和は4、各値の和は1で単純因子の値は非零とする。
`Triple(u, v, t)` の第三引数は任意の可逆な三行三列行列である。
テストでは六つの分割型の全36組で、印付き復元の倍率と一移動での二代数交換・随伴を調べる。
これらの構成検査では全36組のAS性を仮定しない。異なる重みによる座標 `parameters()` を使えない場合でも、
全同型の判定には原稿の局所因子の置換と自己同型の作用が使える。
