# 有限辺のAS補完と全所属

[原稿](../../sections/finite_completion.tex)の手順で、点対の指定なしに順序付きの六関係を調べる。
有理係数の入力で、結論は代数閉包上の標準14641型の左右AS正則性と添字保持類について読む。
SymPy と python-flint を使う。NumPy があれば一素点での検査を先に試す。

```sh
work=$(mktemp -d)
PYTHONPATH=computations python3 - "$work" <<'PY'
from verify_finite_completion import columns, nodal, relations, walsh_sample
import json, pathlib, sys
r = columns(walsh_sample().columnspace()).T
bad = r.copy()
bad[0, 1] += 1
for k, rows in [('walsh', r), ('reject', bad), ('double', relations(-4)),
                ('both', columns(nodal(-2).columnspace()).T)]:
    values = [[str(x) for x in row] for row in rows.tolist()]
    (pathlib.Path(sys.argv[1])/(k+'.json')).write_text(json.dumps(dict(rows=values)))
PY
for k in walsh reject double both
do
  python3 computations/finite_completion.py "$work/$k.json"
done
python3 computations/finite_completion.py "$work/reject.json" --exact
```

関係の成分は `4*i+j` の順、整数か有理数文字列を使う。
`finite` が偽なら適用範囲外で `geometric_as` は `null` となる。
このときは[正次元の辺も扱う判定](edge-completion.md)で[有限切断](edge-sites.md)から一閉点を使う。
有限な場合は `geometric_as` が補完の存在を判定する。
最初の例は `W`、二番目は非AS、三番目は `B`、最後は `B` と `W` の両方である。

* `alternation_rank` は二重交代化の階数。20では核の対称形式が可逆かも調べる。楕円八次被覆型の検査は有理数体上で行える。
* 21なら一閉点を選び、その剰余体で復元する。`point_modulus` は点の剰余体を与える既約多項式、`local_length` は各幾何点の局所長。
* `rank-48` は、標数零に持ち上がる非零小行列式による棄却である。`residue-center` では標数零で隣接階数6を確認した後、四次中心の切断を剰余体で調べる。`prime` と `root` で素点を示す。`direction` は検査した体での行簡約基底に関する値である。
* `--exact` は一素点での棄却・肯定を使わず、選んだ点の剰余体で計算する。各検査は有限回だが、中心切断での有理数の桁数が増えると時間がかかる。

```sh
python3 computations/finite_completion.py "$work/walsh.json" --window > "$work/w.json"
PYTHONPATH=computations python3 - "$work/w.json" <<'PY'
from verify_finite_completion import compare_outer, rational_top, unpack, walsh_sample
import json, pathlib, sys
obj = json.loads(pathlib.Path(sys.argv[1]).read_text())
field, top = unpack(obj)
compare_outer(field, rational_top(walsh_sample()), top)
print(obj['memberships'], obj['modulus'])
PY
```

`--window` の成功時は入力辺を位置12に持つ最高テンソルを出力する。
`modulus` と `tensor` の各成分は低次からの係数列で、有理数なら一次式 `z` を法とする。
この例の点対は次数2、2、16の三閉点をなし、出力は二次体を使う。
入力とは別に与えた有理四窓との外二位置の変換を求め、全成分で比例を確認する。
出力に使った体が印のない補完の最小係数体とは限らない。

```sh
python3 computations/verify_finite_completion.py
python3 -m unittest discover -s tests -p 'test_finite_completion.py'
```

二つの二次体で中心の検査を標数零でも実行するには検算コマンドに `--full` を付ける。
二方向の二元商、純テンソル関係、四つの係数変更も検査する。
