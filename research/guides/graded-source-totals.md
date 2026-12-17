# 通常源から見た添字像の次元

[一類の逆像](../../sections/graded_orbit_dimensions.tex)・[支配表](../../sections/graded_source_totals.tex)・[周期別上界](../../sections/graded_period_modality.tex)・[最大二像](../../sections/graded_maximal_images.tex)。

固定源は uedakazushi/as4 の 57f6b7e615d4b97135d688f11752f98841d9eb6f。
papers/as4-moduli.tex の sec:moduli-scope、通常Cliffordと一交換子の節（2212–2304行付近）、sec:moduli-remaining の一般族表（11083–11192行）を使用する。
一般族表は関係点に対する表である。通常の全群次元は一様倍率を含む。
下の最初の入力を再取得するときは、固定ファイルで表の各行の末尾五整数を
個数、関係空間次元、全群次元、有理商次元、スタック次元の順に空白一区切りで書く。
107行の末尾に改行を置いた SHA-256 は 435a38b36b4921984e8475edf78e77a69caa8be16aa9d0dd8ec54835c5d5c53f。
固定ファイルを読み取れる環境では次で抽出できる（引数は固定ファイルのパス）。

~~~python
from pathlib import Path
import sys
src=Path(sys.argv[1]).read_text().splitlines()[11082:11192]
for line in src:
    if '&' in line and 'endhead' not in line:
        print(*(int(x.rstrip('\\')) for x in line.split('&')[-5:]))
~~~

この表の各行で二つの商次元を照合し、次元と全群次元で合計したものが下の rows。
独立の集計には固定版のトーラス総数、有限群の非スカラー表、単冪型七行、
スカラー有限群四表の次元を用いる。原始四乗根は各符号で次元18、16、15が順に3、3、1。
別の通常成分で同じ添字像を持つものを同一視していない。
後半は四二次式の有限安定群を除くための次元上界の検算である。
全計算は整数上である。

~~~sh
python3 - <<'PY'
from collections import Counter
from itertools import product
rows={24:[2],23:[2],22:[1],21:[1,0,0,1],20:[1],19:[7],18:[15,1,1,1],
      17:[19,6,2],16:[47,20,2],15:[112,36]}
def desc(top,vals):
    return Counter(dict(zip(range(top,top-len(vals),-1),vals)))
moving=desc(18,[2,7,19,35])
ns=desc(19,[1,7,8,33,110])
cy=desc(23,[1,1,0,0,1,1,6,4,0])
neg=desc(24,[2,1,0,1,1,5,1,5,4,0])
quart=desc(18,[3,0,3,1])
unip=Counter([21,15,16,18,16,16,17])
finite=ns+cy+neg+quart+quart
assert [sum(d.values()) for d in (moving,ns,cy,neg,quart,unip)]==[63,159,14,20,7,7]
assert all(finite[d]==v[0] and (moving+unip)[d]==sum(v[1:]) for d,v in rows.items())
total=finite+moving+unip
dom=Counter([18,18,17,17,22,21,15,16,15]+[15]*6+[15]*16)
assert sum(total.values())==277 and sum(dom.values())==31
assert [(total-dom)[d] for d in range(15,25)]==[124,68,25,16,7,1,1,0,2,2]
assert sum(a-b for a,b in zip([63,159,1,48,6],[10,16,0,3,2]))==246
for dims,upper in [([7,3],14),([6,4],12)]:
    assert max(sum(k*(d-k) for k,d in zip(ls,dims)) for ls in product(range(5),repeat=2)
               if sum(ls)==4 and all(k<=d for k,d in zip(ls,dims)))==upper
print('Graded source and period totals verified')
PY
~~~

一般族表の数値照合は各成分の証明の再実行を含まない。
添字付き17成分の被覆、通常表示の一類の逆像が純15次元であること、
周期二と四の上界、九母数を与える二族の構成には通常分類の総数を用いない。

## 照合した固定版の箇所

papers/as4-moduli.tex の blob は 20ab871c28532d2cc0c2bba63bdf557d78eed6f0。
11137行の位数7・14・20・28の剛性軌道16件は[内部での復元と境界](../../sections/large_order_components.tex)の数と一致する。
次は research/proofs/MODULI_ に続くファイル名（末尾 .tex を省略）、blob、使用した主張。
固定版からの入力であり、全証明の独立検証を意味しない。

```
COMPLETE 3047ecc372e8478dedafa8763ca5a1079559f968 thm:moduli-complete
TORUS_TOTAL 51dcf7862be2ec9616fde437e1d1b571f50ac446 cor:moduli-torus-total
RESIDUAL_COUNT a96e81149a27bca2ef177405dfc730b3630eda84 cor:moduli-residual-count thm:moduli-all-unipotent-components
CY_FINITE_COMPLETE 78c025e997f8cbee8fd1d1d7823918a6147f3c39 thm:moduli-cy-finite-complete
STAR_GRAPH_BOUNDARIES db3fa3c0ad33477a46d02330d0e93b004c3b760d cor:moduli-minus-finite-complete
REGULAR_UNIPOTENT_CY bb047cca875cef0822bedaef94e86d1fb31d529b thm:moduli-regular-unipotent-cy-component
JORDAN31_CY 035e42648eadfa80812c4e110eb459c2a481f517 thm:moduli-jordan31-cy-second
COMMON_KERNEL_PENCIL fd39e9ad03a5d24537fc990504c9ae4b8123991e thm:moduli-common-kernel-pencil
SHORT_SCALAR_SPECTRA bd75c37dbcaeaafb41256a98004c0ab8c734582d thm:moduli-short-scalar-spectra
```
