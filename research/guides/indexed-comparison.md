# 添字保持同型と最小周期を計算する

[一辺からの延長と部分跡](../../sections/universal_edge_extension.tex)の
`thm:indexed-polar-comparison`、`prop:indexed-polar-frame`、`cor:indexed-polar-finite-opens` に対応する。
リポジトリ直下で `requirements-symbolic.txt` の依存を使う。

[一点対から復元した四窓](edge-transport.md)では、位置12に入力辺の枠が残る。
一位置の写像を恒等に固定できる場合は、四つの始点で順に
`cor:universal-edge-fibers` の行列を作り、他位置の写像の核直線を確認する。
成功すれば肯定できる。四回とも不成功なら一般の比較を続ける。
周期判定ではこの検査で一移動を先に拾える。

## 入力と出力

```sh
python3 computations/indexed_comparison.py INPUT.json
python3 computations/indexed_comparison.py INPUT.json TARGET.json
python3 -m unittest discover -s tests -p 'test_indexed_comparison.py'
```

各ファイルには四位置を順に並べた辞書式順の256成分を一次元JSON配列で入れる。
値は整数または有理数の文字列で、例えば `"1/3"` を使う。
入力ごとに [全次数認識](../../computations/finite_rank_recognition.py) の
`recognize(w, as_only=True)` を実行し、標準AS窓を与えない入力はエラーにする。
一つの入力なら `minimum_period` が 1, 2, 4 のいずれかを返す。
二つなら `indexed_isomorphic` が添字を固定した同型の存否を返す。
有理入力に対し、同型は代数閉包で調べる。移動を自動で許さない。

四次式がともに零なら線型比較の制限を外す。ともに非零なら
各部分跡とその二乗の跡を比較し、行列の絡み合いの式を解く。
[六つの横断族](component-charts.md)でも使う四位置の軌道次元は四位置変換・巡回で不変なので、不一致なら除く。次元が一致するだけで同型とは判定しない。
可逆な候補が射影的に一つに限られる位置があれば、次の位置の核を取る。
残る場合は一辺の双線型方程式に左枠の行列式の逆元を加え、
右枠の第一列の一成分を1とする四つのアフィン開集合で単位イデアルを判定する。
係数が大きい場合の有理数上の認識と、対称性が残る場合の消去には時間を要し得る。

## 通常表示を含む例

このPython部分をファイルに保存し `PYTHONPATH=computations python3 -P ファイル名` で実行する。
生成する入力は順に対称例、節点例、Walsh例、その枠と全体の倍率を変えた例である。

```python
from pathlib import Path
import json
from verify_finite_rank_recognition import change, nodal, symmetric_sample, walsh_sample
from indexed_comparison import ASWindow
out = Path('build')/'indexed'
out.mkdir(parents=True, exist_ok=True)
ws = {'ci': symmetric_sample(), 'node': nodal(3), 'pair': walsh_sample(),
      'moved': -3*change(walsh_sample())}
for key, w in ws.items():
    (out/(key+'.json')).write_text(json.dumps([str(x) for x in w]))
ci = ASWindow(ws['ci'])
for shift in (0, 1):
    L, R, forms = ci.edge_equations(ci, shift)
    assert (L.cols, R.cols, len(forms)) == (1, 1, 60)
    assert all(not a[0] for a in forms)
g = L.reshape(4, 4)
from sympy import eye, kronecker_product
ordinary = kronecker_product(eye(4), g.inv())*ci.edge(0)
assert ordinary.rank() == 6
```

`window.edge_equations(target, shift=0, start=0)` は、始点 `start` の辺を相手の
`start+shift` の辺へ移す全射影同型を表す。`None` は空を意味する。
返り値が `L, R, forms` のときは、列ベクトル `x, y` を各々射影化し、
全ての `F` に対し `x.T*F*y = 0` と `det(g) != 0` を課す。解が空の場合もある。
ここで `g, h` は `L*x, R*y` を行順に四次正方行列に戻したものとする。
解では自動的に `h` も可逆になる。自分自身を相手に `start=0` で
`shift=0` の解を作用群、`shift=1` の解を一移動として
`cor:universal-edge-fibers` の全軌道を取る。
上の対称例ではいずれも一点であり、一移動の最初の写像を用いて通常表示の六関係を復元している。
一般の場合に全軌道を列挙するコードはここには含めていない。

```sh
set -eu
for name in ci node pair moved; do
    python3 computations/indexed_comparison.py "build/indexed/$name.json"
done
python3 computations/indexed_comparison.py build/indexed/pair.json build/indexed/moved.json
python3 computations/indexed_comparison.py build/indexed/pair.json build/indexed/node.json
```

```text
{"minimum_period": 1}
{"minimum_period": 2}
{"minimum_period": 4}
{"minimum_period": 4}
{"indexed_isomorphic": true}
{"indexed_isomorphic": false}
```

## 二つの有限成分での非消滅

[順序対の有理点](walsh-ordered-pair-rationality.md)で点の認証を別に確認する。
次の検算には同ガイドのPythonブロック冒頭から
`T=sy.Matrix(16,16,[val(*v) for v in product(range(-1,3),repeat=4)])` の行までを取り、
`import finite_rank_recognition as fr` の前で切る。
続けて次を同じファイルに入れ、新しいプロセスで `PYTHONPATH=computations python3 -P ファイル名` を実行する。

```python
from flint import nmod_mat
from indexed_comparison import polar, primitive, rotate
from verify_finite_rank_recognition import nodal
p = 65521
def invariant_table(tensor):
    w = primitive(tensor)
    d = polar(w)
    h = sum(x*y for x, y in zip(w, d)) % p
    assert h
    def matrix(x, i):
        return nmod_mat(16, 16, [a % p for a in rotate(x, i)], p)
    def partial(x):
        return nmod_mat(4, 4, [sum(x[4*i+b, 4*j+b] for b in range(4))
                               for i in range(4) for j in range(4)], p)
    rows = []
    for slot in range(4):
        m = matrix(w, slot)*matrix(d, slot).transpose()*pow(h, -1, p)
        assert m.rank() == 6
        a, b = partial(m**2), partial(m**3)
        words = [nmod_mat(4, 4, [int(j % 5 == 0) for j in range(16)], p)]
        for x in words:
            for y in (a, b):
                z = x*y
                if nmod_mat([r.entries() for r in words+[z]], p).rank() > len(words):
                    words.append(z)
        assert len(words) == 16
        sq = a*a
        rows.append(int(sum(sq[j, j] for j in range(4))))
    return h, rows
assert invariant_table(T) == (61783, [42482, 19289, 57444, 4267])
assert invariant_table(nodal(3)) == (19020, [41844, 14526, 41844, 14526])
print('two points, eight full matrix algebras')
```

最後に `two points, eight full matrix algebras` と出る。
語の線型包が増える間だけ追加し、各例の四位置で語の階数16と元の作用素の階数6を検査する。
素数65521の還元で確認するのは、原始整数係数を使った四次式・語の小行列式・跡の差の非消滅である。
AS性の十分条件は各例の認証を参照する。

## 一素数での全次数認証

[有限辺の節](../../sections/finite_rank_recognition.tex)の `prop:residue-center-certificate` と
[実装](../../computations/residue_center.py) に対応する。
`certify_by_reduction(w, prime=65521)` は有理数の四テンソルに対する十分条件を試す。
素数は 2 以上 65521 以下で、NumPy の符号付き64ビット整数で扱う。
積和は毎回還元し、項数は高々64、各積の絶対値は 2 の32乗未満である。
関係と経路は非主元列を残す行簡約を用い、中心は長さ5の四頂点の交換式の核から取る。

* 入力を原始整数化し、二つの隣接階数を整数行列で確認する。
  同じ剰余でも有理数上の階数が違えば結論が変わる。
* 剰余で各縮約階数と三次・四次の交叉を検査する。中心の五次元基底を
  `g0,...,g4` として四つの `gj-aj*g0` を課し、成功した方向 `(a1,a2,a3,a4)` を返す。
  検査するのは長さ13までの商次元と長さ12未満の右ソクルである。
  中心の基底や切断方向を有理数に持ち上げる必要はない。
* `None` は判定保留を表す。全入力判定の有限辺・軸なしの分岐では、
  認証できた場合だけこの結果を採用する。NumPy がない場合も有理数上の検査へ進む。
  成分への所属には別途、標数零での有限性と対称軸の判定を使う。

次をファイルに保存し、`PYTHONPATH=computations python3 -P ファイル名` を実行する。
素数3で不合格となる正則例、階数を変えた反例、二成分の交叉、初めの切断が失敗する二例を含む。

```python
from itertools import product
from sympy import Matrix, eye
from finite_rank_recognition import recognize
from residue_center import certify_by_reduction, primitive
from verify_finite_rank_recognition import change, nodal, walsh_sample
from verify_parallel_third_rectangle import third_rectangle

w = walsh_sample()
assert certify_by_reduction(w, 3) is None
assert certify_by_reduction(-w/53, 53) == (0, 0, 0, 0)
assert recognize(w) == ['W']
bad = Matrix(16, 16, primitive(w)) + 65521*eye(16)
assert bad.rank() == 16 and certify_by_reduction(bad) is None
assert recognize(bad) == 'outside-X'
node = nodal(-2)
assert certify_by_reduction(node) == (0, 0, 0, 0)
assert recognize(node) == ['B', 'W']
for args in ((1, 2, 3), (2, 3, 5)):
    data = third_rectangle(*args)
    r = Matrix(16, 16, [data.get(k, 0) for k in product(range(4), repeat=4)])
    assert certify_by_reduction(r) == (0, 0, 1, 0)
    assert recognize(r) == ['W']
print('two primes, rank guard, intersection and two later cuts')
```

順序対の有理点については、上の非消滅検算と同じく `T` を作る行までを取り、
その直後に次を入れて新しいプロセスで実行する。ここでは全次数判定と添字保持同型判定も行う。

```python
from finite_rank_recognition import recognize
from indexed_comparison import ASWindow
from residue_center import certify_by_reduction
from verify_finite_rank_recognition import change
assert certify_by_reduction(T) == (0, 0, 0, 0)
assert recognize(T) == ['W']
win = ASWindow(T)
assert win.minimum_period() == 4
assert win.isomorphic(ASWindow(-3*change(T)))
print('ordered pair: W, period four, isomorphic after change of frames')
```

他の比較には `python3 -m unittest discover -s tests -p 'test_residue_center.py'` を使う。
標数零での別検算は `python3 computations/verify_finite_rank_recognition.py` で実行できる。
後者は収録例について `compare_lifts=True` を指定し、良還元による短縮を使わない。

## 自由軌道の表と代表の定義体

[主原稿](../../sections/universal_edge_extension.tex)の
`thm:orbit-linear-frames` は閉性を仮定せず、各位置の安定群で固定される行列の基底を作る。
小行列式は入力点で消えても、その軌道上で恒等零でなければ使える。
自由軌道での係数体の判定は `cor:free-orbit-algebras` を参照する。
この一般の構成に必要な一様な次数の決定や中心的単純環の分裂判定は実装に含めていない。

`prop:polar-trace-tables` の開集合では次を実行できる。
冒頭の例で作った節点例を使う。
四次式が零、二つの行列が全行列環を生成しない、または四つの作用素のいずれかが
階数6でないとき、結果の `trace_tables` は `null` となる。窓の非同型や非正則性は意味しない。

```sh
python3 computations/indexed_comparison.py --trace-tables build/indexed/node.json
```

成功時は四位置の順に、各位置で四つの表 G, T2, T3, U を返す。
各表は十六次正方行列で、出力は行順に並べた256個の有理数文字列である。
一辺の両端の G, T2, T3 と始点の U の七表を比較すれば十分である。
四位置の表を巡回させて元に戻る最小の正数が最小周期となる。
係数が大きいと出力も大きくなる。通常の二入力の同型判定ではこの表を作らない。

次を `PYTHONPATH=computations python3 -P ファイル名` で実行する。

```python
from indexed_comparison import ASWindow
from verify_finite_rank_recognition import change, nodal
w = nodal(3)
tables = ASWindow(w).trace_tables()
assert tables is not None and tables == ASWindow(-3*change(w)).trace_tables()
assert tables[:2] == tables[2:] and tables[0] != tables[1]
assert all(len(slot) == 4 and all(len(t) == 256 for t in slot) for slot in tables)
```

順序対の有理点のコードに続けるなら、次で最小周期4と枠変更の不変性を検算できる。

```python
tables = win.trace_tables()
assert tables is not None and all(tables[0] != t for t in tables[1:])
assert tables == ASWindow(-3*change(T)).trace_tables()
```

単体テストでは、G の逆行列と T2, T3 から二つの生成元の右乗法を復元する。
両端の G と U から作用素 M を戻し、列空間が元の六関係と一致することも検査する。
語の独立性の検査では素数65521で従属なら必ず有理数上で再計算する。
