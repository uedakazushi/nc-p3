# 30節点四次三様体型の一枠・二枠と標識

[一部の枠を与えた場合の上界](partial-frames.md)と[最大成分の標識体](../../sections/walsh_representative_fields.tex)に続き、[指定した後の指数](../../sections/walsh_frame_indices.tex)を求める。体の上の点は幾何的な同型類に、指定した位置の射影枠と、二十点のうち順序なしで選んだ d 点を加えた一般点とする。二十点全体の番号付けの偶奇を追加しても次の表は変わらない。

| 指定する枠 | d | 残る射影枠の指数 | 四枠を揃える最小次数 |
|---|---|---|---|
| 一つまたは二つ | 奇数 | 全て 1 | 1 |
| 二つ | 偶数 | 両方 2 | 2 |
| 一つ | 4 で割って 2 余る | 全て 2 | 2 |
| 一つ | 4 の倍数 | 両隣 2、反対 4 | 4 |

d は 0 と 20 を含む。二枠を隣接させると、指定した一辺からの AS 補完に対する最小次数を与える。この場合、全標識体の中だけで体を選ぶなら最小次数は 20 となる。一枠も指定しないとき、四枠の共通分裂次数の最大公約数と最小次数の一致はこの表からは従わない。

## 再現

SymPy と python-flint、素点を使う短い検算には NumPy を用いる。

```sh
python3 computations/verify_walsh_frame_indices.py
python3 -m unittest discover -s tests -p 'test_walsh_frame_indices.py'
```

* 二位置移動と各文字の作用を、三色ずつの全 36 語で照合する。十六点で作用するアフィン変換の交換子を、原点変更と平行移動の全組合せで検査する。係数を共役に移す対角操作は四つの座標点を個別に保つ。この四点で同時軌道を求めるときは線型な平行移動だけを用いる。
* すべての二枠で偶数個の部分集合、一枠で 4 の倍数個の部分集合が保たれることを検算する。四つの固有直線の置換と二固有空間の交換も調べる。分裂体の同定と、一般点から半線型作用を残す特殊化は本文の論証による。
* 有理係数の例では切断の階数を標数零で求め、四次中心の判定を 65521 の上で行う。入力辺だけからも AS 補完を求め、二つの外枠の変換で元の 256 成分に射影的に一致することを確認する。実数上で補完できないことは複素共役との積が負のスカラーであることから従う。点の剰余次数が全て偶数という条件だけでは結論しない。

次の操作で例の有理係数の六関係を取り出せる。

```sh
work=$(mktemp -d)
PYTHONPATH=computations python3 - "$work/edge.json" <<'PY'
import json, pathlib, sys
from verify_walsh_frame_indices import example
r, _ = example()
rows = [[str(x) for x in a] for a in r.tolist()]
pathlib.Path(sys.argv[1]).write_text(json.dumps(dict(rows=rows)))
PY
python3 computations/edge_completion.py "$work/edge.json"
```

補完体の多項式は定数項から `5/2, -3, 1` である。判別式は −1 であり、体は有理数に −1 の平方根を加えたものになる。`verify_walsh_frame_indices.py --exact` は一辺から再補完する際の中心の計算にも標数零を使う。これは上の再現に必要な素点での認証とは別の、時間のかかる検算である。
