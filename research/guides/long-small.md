# 有限非対称成分の一般被約性

[長い印](../../sections/finite_long_site.tex)の三重以上への帰着、両方または片方で対合が零の場合の排除までを共有する。
両方が非零なら[共通表示](../../sections/long_site_square.tex)と[六次因子](long-sextic.md)から[小行列による証明](../../sections/long_site_small.tex)に進める。
対象は四辺有限で両反対非同定の成分の幾何学的一般点である。特殊点での重複は許す。

```sh
python3 computations/verify_long_site_square.py
python3 computations/verify_long_site_sextic.py
python3 computations/verify_long_site_small.py
```

- 有理数上で Singular の標準基底を使う。比の逆元を追加し、各座標への消去式の値の生成するイデアルが単位であることを確認する。どの比でも消去式の少なくとも一つがその座標の零多項式にならない。四つの頂点で重み付き斉次性と二つの対角ブロックを、四つの隣接対で二組の独立な倍率と例外比を考慮する。
- 比1では比例条件の次元と階数8以下での次元を検算する。動く比からの特殊化は本文の射影化を用いる。比1と負一の十点は各候補で恒等的消滅を否定するために使う。verify_long_site_polar と verify_long_site_minus の一部の関数を再利用する。
- 入力を固定した再実行には空の保存先を用いる。

```sh
python3 scripts/replay_classification.py --extended --only verify_long_site_small --run build/long-small --bind-sources thm:long-site-small
```

二証明の参照差は次で調べる。台帳と明示参照からのコマンド比較であり、関数の再利用や暗黙の依存は別に確認する。
従来経路は189群、別証明は188群である。従来経路だけにある実行群は long_site の sides, minus, ratio, corner の四つ、別証明だけにあるのは square, small, sextic の三つである。

```sh
PYTHONPATH=scripts python3 -P - <<'PY'
from classification_dependencies import *
from replay_classification import jobs
import classification_dependencies as c
idx=index(DEFAULT_ROOT)
c.index=lambda root:idx
A=[]
for k in ['thm:finite-generic-reduced','thm:long-site-short-reduced']:
 r=trace(DEFAULT_ROOT,[k],include_statements=True)[0]
 assert not r['summary']['cycle']
 print(k,len(r['nodes']),len(jobs(r)))
 A.append(r)
for i in (0,1):
 p=set(jobs(A[i]))-set(jobs(A[1-i]))
 print(i,p)
 print(sorted(k for k in set(A[i]['nodes'])-set(A[1-i]['nodes']) if 'long-site' in k))
PY
```
