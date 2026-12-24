# 巡回五次の通常表示と実現体

[証明](../../sections/cyclic_unmarked.tex)の母数は有理数 $s\ne0,1$。
二つの入力空間の枠を外し、代数閉包上で指定した次数付き同型類となる代数を求める。
[一辺での計算](../../sections/edge_classes.tex)の二枠を指定した剰余体とは区別する。
例えば平行移動の類の最小次数は $s=11,4,2$ の順で $1,2,4$ となる。
各母数で枠を固定すればどれも4である。

## 再現

Python、SymPy、python-flint を使う。負の分数の前に `--` を入れる。

```sh
python3 computations/cyclic_unmarked.py --degree 11
python3 computations/cyclic_unmarked.py --degree 4
python3 computations/cyclic_unmarked.py --degree 2
python3 computations/cyclic_unmarked.py --degree -- -16/9
python3 computations/verify_cyclic_unmarked.py
python3 -m unittest discover -s tests -p test_cyclic_unmarked.py
```

初めの四出力は `1`、`2`、`4`、`2`。次数判定は分子・分母を素因数分解し、
各素因子を FLINT で確認する。次数2で実現体も計算するときは、
六変数の二次形式の整数零点を箱を広げて探す。解の存在は証明済みだが、
母数が大きい場合の時間・メモリには上限を設けていない。

```sh
python3 computations/cyclic_unmarked.py -- -16/9 | python3 -c '
import json, sys
d = json.load(sys.stdin)
t = d["translation"]
print(d["group"], t["degree"], t["polynomial"])
print(*t["rows"][0])'
```

`--degree` を外すと JSON を出力する。六関係を $e_i\otimes e_j$ の順
（0起点で列番号 $4i+j$）で横に並べる。各有理数は文字列。

- `shifts` は有理な枠で $1,P,P^2,P^3$ による四つの $6\times16$ 行列。
- `translation` は $H$ による平行移動。`degree` を $m$ とし、
  `polynomial` は $z-1,z^2-D,\Phi_5(z)$ のいずれかの係数を定数項から並べる。
  `rows` は $6\times16$ 行列で各成分が $1,z,\ldots,z^{m-1}$ の係数列。
  $m=1,2$ の `norm_witness` はノルム解の $1,\zeta,\zeta^2,\zeta^3$ の
  四係数をそれぞれ同様に表す。$m=4$ では $z=\zeta$。
- `group` が `F20` ならこの五つで全類を尽くす。$s=16,-16/9$ では `S5` で、
  $P,P^3$ の類が一致するため、ここで得るのは七類のうち四類である。
  与えた幾何的な類の最小実現次数を求めており、その次数の全定義体や
  同じ体上の異なる全ての形式を列挙するものではない。

検算は元の関係空間からの枠の変更、行列の四乗、2進の剰余条件、ノルム、
実現体の次数と既約性、六行の独立性、対称な六関係への逆変換を含む。
一般の存在証明は本文の有理ノルムの補題と Hasse–Minkowski の定理を用いる。
