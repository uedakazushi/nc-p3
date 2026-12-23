# 局所主イデアルで切る三点と有限被覆

[主原稿](../../sections/finite_principal_trisecant.tex)。Python 3 で assert を有効にする。束の次数と切断数は整数で計算する。単項式の完全交叉の検査は、主イデアルの生成元が零因子になる小例で残余の長さの式を照合するものである。任意の局所因子への証明は主原稿の完全跡と乗法の議論による。

- [二つのスクロール](../../sections/opposite_trisecant_scroll.tex)では、残余の持上げと共通の可分解な一式の存在までを使う。一般母線で従属する場合は直線束の次数が正なので、二列の対応が有限個であることは不要である。
- [曲線状の重複印](../../sections/finite_curvilinear_contractions.tex)の四式の完全交叉、二重点の二行列式と[三重点以上の法方向](../../sections/finite_long_site.tex)では、反対二位置での同じ長さ3の直線切断だけを排除する。二重点の二行列式では長さの上界が必要であり、相異なる三点の禁止だけでは足りない。
- [被約な許容二印](../../sections/finite_two_mark_trisecant.tex)の禁止条件では固有直線から反対二位置で同じ三点が出る。特異な底での巡回形と、隣接する三割線の場合にも適用する。
- [接平面の直接検証](finite-tangent-pencil.md)と合わせる。一般点で全ての局所因子が曲線状となった後に、各因子の全イデアルが主であることを使う。指定した一点の曲線状性だけでは他の因子には適用できない。

```python
from itertools import product
T=(2,1,1)
S=tuple(a+b for i,a in enumerate(T) for b in T[i:])
assert (len(S),sum(S),sum(x+1 for x in S))==(6,16,22)
assert sum(S)-17==-1 and sum(x+1 for x in S)-17==5
assert 2*(sum(T)-len(T))+2==4
for m in range(1,max(T)+2):
    assert sum(max(0,n+m-1) for n in T)==3*m+1>=4
# For a local monomial complete intersection, divide by a
# possibly nilpotent generator.  Includes the zero and unit ideals.
def ideal(M,f):
    return {x for x in M if all(a>=b for a,b in zip(x,f))}
n=0
for a,b in product(range(1,6),repeat=2):
    M=set(product(range(a),range(b)))
    for u,f in product(product(range(a+1),range(b+1)),repeat=2):
        I=ideal(M,u)
        R={x for x in M if tuple(j+k for j,k in zip(u,x)) in M}
        uf=tuple(j+k for j,k in zip(u,f))
        assert len(I)==len(R)
        assert len(M-ideal(M,uf))==len(M-I)+len(R-ideal(R,f))
        n+=1
print('local checks',n,'residual',20-3,'image lower bounds',4,3*1+1)
```

```text
local checks 8100 residual 17 image lower bounds 4 4
```

[接平面の参照検査](finite-tangent-pencil.md)と同じ Python プロセスで次を続ける。
重複印の排除と二成分被覆では局所主の証明だけを使う。別の重み付き被覆には独立なスクロールの証明も残っている。
これは実際に明示された参照の集計で、文章中の暗黙の依存がないことは保証しない。

```python
for x in ['thm:two-mark-trisecant','thm:curve-contraction-intersection',
          'cor:curve-contraction-dimension','prop:long-site-jet','prop:double-site-paired-lines']:
    assert 'thm:principal-trisecant' in alldag[x]
for x in ['lem:principal-scroll-lift','thm:principal-trisecant','cor:principal-finite-route']:
    print(x,len(gather([x])))
for k in ['thm:finite-generic-reduced','lem:finite-pair-direct','thm:weight-cover-finite']:
    s=route207(k)
    assert {'thm:principal-trisecant','thm:finite-generic-curvilinear'} <= s
    assert not s & {'thm:finite-nineteen-excluded','prop:ambient-generic-curvilinear',
                    'cor:principal-finite-route','thm:global-as-recognition','thm:seventeen-global-cover'}
    if k != 'thm:weight-cover-finite':
        assert not s & {'thm:opposite-scroll-trisecant','lem:scroll-unique-determinant'}
    print(k,len(s))
```

```text
lem:principal-scroll-lift 107
thm:principal-trisecant 490
cor:principal-finite-route 632
thm:finite-generic-reduced 622
lem:finite-pair-direct 912
thm:weight-cover-finite 936
```

## 十四支持以上の単純印

[二つの和の下界](../../sections/finite_seventeen_site_pencils.tex)では、正次元の切断で固定される両核の長さを同じ相対鉛筆で測る。有限切断では割線の三角形が共通三割線を与え得る。四節点では一方の平面切断の外だけを数える。五、六節点では残余全体を数える。この区別により、三角形を許し得る超平面は順に一枚、二枚、二枚になる。

次の検算は必要数以上の辺を使う単純グラフを全て調べる。節点と支持の対応、接線、二重節点が動く場合の長さの上界は本文の証明による。続いて[原稿の参照網](manuscript-links.md)の変数を用いて、旧横断二重点の比較を要する箇所が新証明に入らないことを明示参照について調べる。

```python
from itertools import combinations
from pathlib import Path
import json
for k,lower,cap in [(4,7-2,1),(5,13-4-1,2),(6,13,2)]:
    pairs=list(combinations(range(k),2))
    tris=[set(combinations(t,2)) for t in combinations(range(k),3)]
    counts=[sum(t<=set(edges) for t in tris)
            for size in range(lower,len(pairs)+1)
            for edges in combinations(pairs,size)]
    assert min(counts)>cap
    print(k,lower,len(counts),min(counts),cap)
R=json.loads(Path('research/results/coverage.json').read_text())['results']
pending={x['proof'].split(':',1)[1] for x in R if x['status']=='proof_review_required'}
new='thm:finite-curvilinear-fourteen-mark-bound'
last='cor:fourteen-32222-low-ranks-excluded'
assert new in alldag[last] and 'thm:principal-trisecant' in alldag[new]
assert not any(':fourteen-' in x for x in gather([new]))
assert not pending & gather([last,'lem:finite-pair-direct','thm:class-coordinates'])
print(len(gather([new])),len(gather([last])),len(pending))
```

```text
4 5 7 2 1
5 8 56 4 2
6 13 121 12 2
513 514 161
```
