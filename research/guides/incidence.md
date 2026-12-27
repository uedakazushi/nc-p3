# 全交叉の再現と判定条件

[主稿の名称と記号](../../sections/component_names.tex)を用いる。多重交叉の語では [二成分表の凡例](../../sections/negative_walsh.tex) の順に `L Q N P S E B C W` を $\mathrm{Tet}$、$\mathrm{QC}$、$\mathrm{Sk}$、$\mathrm{CP}$、$\mathrm{P}_{7}$、$\mathrm{Exc}$、$\mathrm{O}_{8}$、$\mathrm{Q}_{4,2}$、$\mathrm{Q}_{30}$ と読む。

[成分](../../sections/global_as_orbits.tex)・[非空性](../../sections/component_nerve.tex)・[二交叉](../../sections/negative_walsh.tex)・[既約分解](../../sections/higher_incidence.tex)・[生成と判定](../../sections/incidence_verification.tex)。

標数零の代数閉体上のAS開集合で被約交叉を扱う。既約成分のリストと幾何的な分解則を入力とする。スキームの重複度や同型軌道をこの有限集合計算だけから判定しない。

~~~sh
python3 computations/verify_higher_incidence.py --tables
~~~

最初の二つの記号検算は有理数上の留数と合流の恒等式、末尾の周期例は整数重みである。枝の一般点の所属と各下集合から極大元を取る。64閉包の全2016組、削除不能な族、所属判定の最小系を調べる。削除不能性は部分族で保たれるので、第五段が空ならそれ以上の探索は不要。17成分の全131071非空選択については所属のビットマスクから非空性を別に求める。

標準の再実行は引数なしで計算入力に固定する。追加の --tables では序論・幾何の成分表・再開用一覧の名称と記号を照合する。さらに三つのTeXファイルから17成分の射影次元・商次元・周期、九成分の二交叉、閉包規則、分解表を読む。位数3の二成分の射影次元は各59である。旧コードの一括配列は末尾二値が60だった。孤立成分で他の元との包含がないため、交叉と位相の出力に影響せず、以前の個数検査では誤りを検出できなかった。位数4の二成分は各60のままとする。[証明](../../sections/intrinsic_elliptic_splits.tex)で接空間の上界と軌道・族の下界を照合する。

## 誤記を入れた写しでの対照検査

次は対象ファイルを書き替えず、別々の写しで各変更に対する拒否を確認する。通常のPythonと同じく assert を無効化しない。

~~~sh
PYTHONPATH=computations python3 -P - <<'PY'
from pathlib import Path
from tempfile import TemporaryDirectory
from verify_higher_incidence import incidence, compare_manuscript

data = incidence()
changes = [
    ("global_as_orbits", r"\mathrm{Ei}_{\omega^{\pm1}}&59", r"\mathrm{Ei}_{\omega^{\pm1}}&60"),
    ("negative_walsh", "&61&73", "&61&72"),
    ("higher_incidence", "LP,LN,NP,LE,LC,NPB", "LP,LN,NP,LE,LC"),
    ("higher_incidence", r"LQPE\cup K", "LQPE"),
]
sources = {k: Path("sections", k+".tex").read_text() for k, _, _ in changes}
with TemporaryDirectory() as d:
    root = Path(d)
    (root/"sections").mkdir()
    for key, old, new in changes:
        assert sources[key].count(old) == 1
        for name, s in sources.items():
            (root/"sections"/(name+".tex")).write_text(s.replace(old,new) if name == key else s)
        try:
            compare_manuscript(*data, root)
        except AssertionError:
            print("Rejected", old)
        else:
            raise RuntimeError(old)
PY
~~~
