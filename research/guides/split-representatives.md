# 可逆二平面分解の三成分の代表

[原稿](../../sections/split_representatives.tex) では、幾何学的な添字保持類が定義された体上で、第一辺と最高テンソルを構成する。以下は有理数の座標から同じ類の有理係数の代表を作る手順である。既に与えられた有理形式どうしの有理同型を判定する手順とは区別する。

## 座標と端の値

```sh
python3 computations/split_representatives.py --mixed 6
python3 computations/split_representatives.py --mixed -2
python3 computations/split_representatives.py --extra 1
python3 computations/split_representatives.py --extra -2
python3 computations/split_representatives.py --extra -1
python3 computations/split_representatives.py --jordan
python3 computations/split_representatives.py --isolated
```

|入力|類と最小周期|
|---|---|
|`--mixed M`|調和六直線型。M は a²+a⁻² で、値は任意。周期1。|
|`--extra B`|複比六直線型。B は b で、零を除く。1 と −1 で周期1、他は周期2。|
|`--jordan`|b=−1 の非閉軌道。周期1。|
|`--isolated`|六次式で得られていた等調和五直線型の一類。周期1。|

`--extra -1` と `--mixed 2` は同じ閉軌道を指定する。`--jordan` はその閉軌道に移る別の類である。この重複以外は、三成分に属する全類がそれぞれ一度現れる。代数閉包上の一般の値での構成は本文に従う。

## 一辺と四窓

```sh
work=$(mktemp -d)
python3 computations/split_representatives.py --isolated --export edge
python3 computations/split_representatives.py --isolated --export window > "$work/iso.json"
python3 computations/finite_rank_recognition.py --as-only "$work/iso.json"
python3 computations/split_representatives.py --extra -1 --export window > "$work/closed.json"
python3 computations/split_representatives.py --mixed 2 --export window > "$work/shared.json"
cmp "$work/closed.json" "$work/shared.json"
python3 computations/split_representatives.py --jordan --export window > "$work/jordan.json"
python3 computations/finite_rank_recognition.py --as-only "$work/jordan.json"
```

`edge` は16行6列を行優先にした有理数の文字列96個、`window` は辞書順の原始整数座標256個を返す。両方の正則性判定は `true`、`cmp` は一致する。`edge_chart` は密な部分をパラメーターで表示する。

```sh
PYTHONPATH=computations python3 - <<'PY'
from split_representatives import edge_chart
for name in ('mixed', 'extra', 'isolated'):
    parameters, matrix, bound = edge_chart(name)
    print(name, len(parameters), matrix.shape, bound)
PY
python3 computations/verify_split_representatives.py
python3 -m unittest discover -s tests -p test_split_representatives.py
```

変数は順に29、30、29個、Plücker座標の次数上界は16、19、12である。最初の二成分では、最初の変数 s はそれぞれ (M+2)/(M−2)、−B を表す。正規化した二枠を動かして得た多項式行列への斉次代入の核で、境界での成分所属もテストできる。実際の消去の完了を意味しない。

検算は第一切断の六列、第二切断のSchur式、二次体の基底変換、複比六直線型の作用素、孤立型の十六の跡と六次式での剰余を扱う。被覆次数には、微分の計算に加えて本文の安定群と枠の議論が必要である。
