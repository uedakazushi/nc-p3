# 一辺から補完を取る最小次数

[一辺の判定](edge-completion.md)が返す四テンソルを、入力辺の二枠を変えずに有理数体または二次体で書き直す。[原稿](../../sections/edge_outer.tex)では位置3の行列環を求め、二次曲線に帰着し、ノルムによる降下で有理点を判定する。位置0の行列環も同じ方法で求められる。印そのものの定義体を小さくする問題は[部分標識と枠](walsh-frame-indices.md)を参照。

```sh
work=$(mktemp -d)
PYTHONPATH=computations python3 - "$work" <<'PY'
import json, pathlib, sys
from sympy import eye
from verify_edge_outer import anisotropic, example, real_split
for name, r in [('split', anisotropic()), ('real', example()[0]), ('three', real_split()[0]),
                ('outside', eye(16)[:6,:])]:
    rows = [[str(x) for x in v] for v in r.tolist()]
    (pathlib.Path(sys.argv[1])/(name+'.json')).write_text(json.dumps(dict(rows=rows)))
PY
for k in split real three outside
do
  python3 computations/edge_completion.py "$work/$k.json" --minimal
done
python3 computations/edge_completion.py "$work/three.json" --minimal --window > "$work/w.json"
PYTHONPATH=computations python3 - "$work/w.json" <<'PY'
import json, pathlib, sys
from verify_edge_outer import check_edge, edges_of, real_split, unpack
data = json.loads(pathlib.Path(sys.argv[1]).read_text())
f, w = unpack(data['minimum'])
assert data['minimum']['modulus'] == ['-3','0','1']
assert check_edge(f, edges_of(w, f), real_split()[0])
print('Verified the six input relations over the real quadratic field')
PY
```

入力は `rows` の有理数六行十六列。`geometric_as` が真の場合だけ `minimum` を返す。

* 最上層の `modulus` が最初の復元体、`minimum` の中の `degree` が最小次数、`modulus` がその次数の体の定義多項式。`--window` では両方の `tensor` にそれぞれの体での256成分を入れる。係数は定数からの順である。最小次数の体は一意とは限らない。
* 二次曲線を使ったときは `conic` に式 $a x^2+b y^2=z^2$ の係数 $a,b$ を出す。`point` は有理解。曲線が分裂しない場合、`obstruction` は平方を除き降下した段階での障害を示す。`real,A,B` は両方が負、`residue,A,B,p` は $p$ が平方因子のない $B$ の奇素因子で $A$ が $p$ で非平方のときである。
* 上の順に、二次体から有理数体への降下、実数上での障害、実数上では分裂するが素数3での障害、幾何的な棄却を試す。素数3の例は $x^2-3y^2=-1$ の不可能性からも直接確認できる。

```sh
python3 computations/verify_edge_outer.py
python3 -m unittest discover -s tests -p 'test_edge_outer.py'
```

SymPy、python-flint を使う。有限辺では NumPy があれば素点でAS性を認証する。`--exact` は両非分裂例で中心を標数零で計算する。`--full` では PATH 上の Singular も使い、巡回例で動く四次の印からの降下を加える。三次以上の点の体では、跡零部分を整数行列にして列の格子の基底に移し、LLLで行を短くしてから曲線を取る。元の有理線型空間だけを使う。ノルムの解は二次元格子での反射により縮める。係数の整数因数分解、点の次数が高い場合の消去には時間がかかる。

検算は両位置の行列環の次元・積・分裂体上の生成を調べ、出力の隣接辺、交叉と外二枠を変更した全成分を照合する。二次体の一致する例と異なる例を含む。合成体を明示するのは後者の照合だけである。
