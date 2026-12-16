# 第二補完の四次中心と導分

[二つの有理点からの持上げ](../../sections/klein_euler_open.tex)を使う。
[第二補完の幾何学的一般点のAS性](../../sections/klein_two_doublets.tex)は階数8の合流点による。
これが次数別のHilbert下界を与える。[階数10の点](../../sections/klein_doublet_boundary.tex)の
全次数の証明から二中心の双対完全性も使う。中心の変形には[交換子とEuler導分](../../sections/quartic_euler_lifting.tex)の最初の命題だけを使う。

```sh
python3 computations/verify_klein_euler_open.py
python3 scripts/replay_classification.py --extended --only verify_klein_euler_open --run build/klein-euler --bind-sources thm:klein-euler-two-points
```

保存先は未使用のものを取る。両標本で経路基底と中心核は有理数上で計算する。
導分の行列の階数下界と中心商の次元上界に法1009を使う。
四次中心が五次元で四中心上自由になると、内導分とEuler倍で導分は少なくとも140次元である。
法1009では導分が高々140次元なので、標数零で両者の和が全導分になる。
従って階数条件のスキームの局所環で四次中心が持ち上がる。
二つ目の標本では楕円曲線の符号を固定して四関係空間の一致を照合する。

## 八起点での三つの差し替え

次の三箇所で同じ結論を与える別証明を使える。

- 第二補完の四変数での中心核には上記の三関数体の系を使う。二変数と楕円曲線にも適用できる。Walshの対称窓で別に使う二変数コードへの参照は残す。
- [一般被約性](long-small.md)には両対合が非零になった後の小行列の証明を使う。
- [片側直交](long-contact.md)には六次式の高次消滅の系を使う。階数5以下の検査と四錐での障害は残す。

数学版2463で元の八起点の実行群502から六つが外れ、五つが加わる。
三つの主張を別証明に接続した場合の直接参照を次で確認する。
別のコードからの関数の再利用、暗黙の数学的入力や記号の定義は別に点検する。
既存の計算資産と標準の検証経路はそのまま維持する。

```sh
PYTHONPATH=scripts python3 -P - <<'PY'
from classification_dependencies import DEFAULT_ROOT,ROOTS,index,trace
from replay_classification import jobs
import classification_dependencies as dep

idx=index(DEFAULT_ROOT)
dep.index=lambda root:idx
def view():
    r=trace(DEFAULT_ROOT,ROOTS)[0]
    print(r['summary']['cycle'],flush=True)
    assert not r['summary']['cycle']
    print(r['summary'])
    return jobs(r)

before=view()
metadata,cites,tests=idx[3],idx[4],idx[6]
for old,new in [
    ('thm:klein-generic-central-parameters','cor:klein-euler-three-fields'),
    ('thm:finite-generic-reduced','thm:long-site-short-reduced'),
    ('lem:long-site-single-slice','cor:long-site-contact-slice')]:
    metadata[old]={new}
    cites[old]=set()
    tests[old]=set()
after=view()
print(len(before),len(after))
print(sorted(set(before)-set(after)))
print(sorted(set(after)-set(before)))
assert all(before[k]==after[k] for k in set(before)&set(after))
PY
```
