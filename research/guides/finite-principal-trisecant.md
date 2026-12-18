# 局所主イデアルで切る三点と有限被覆

[主原稿](../../sections/finite_principal_trisecant.tex)。Python 3 で assert を有効にする。束の次数と切断数は整数で計算する。単項式の完全交叉の検査は、主イデアルの生成元が零因子になる小例で残余の長さの式を照合するものである。任意の局所因子への証明は主原稿の完全跡と乗法の議論による。

- [二つのスクロール](../../sections/opposite_trisecant_scroll.tex)では、残余の持上げと共通の可分解な一式の存在までを使う。一般母線で従属する場合は直線束の次数が正なので、二列の対応が有限個であることは不要である。
- [曲線状の重複印](../../sections/finite_curvilinear_contractions.tex)の四式の完全交叉、二重点の二行列式と[三重点以上の法方向](../../sections/finite_long_site.tex)では、反対二位置での同じ長さ3の直線切断だけを排除する。二重点の二行列式では長さの上界が必要であり、相異なる三点の禁止だけでは足りない。
- [被約な許容二印](../../sections/finite_two_mark_trisecant.tex)の禁止条件では固有直線から反対二位置で同じ三点が出る。特異な底での巡回形と、隣接する三割線の場合にも適用する。
- [接平面の直接検証](finite-tangent-pencil.md)と合わせる。曲線状の局所環のイデアルは全て主なので従来の共通三割線禁止をこの結果から導いてもよい。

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

[接平面の参照検査](finite-tangent-pencil.md)を実行した同じ Python プロセスで次を続ける。既存の仮定から局所主性が従う箇所に限って置き換える。明示された参照の集計で、暗黙の依存がないことは保証しない。

```python
for x in ['thm:two-mark-trisecant','thm:curve-contraction-intersection',
          'cor:curve-contraction-dimension','prop:long-site-jet']:
    dag207[x].discard('thm:finite-nineteen-excluded')
    dag207[x].add('thm:principal-trisecant')
for x in ['lem:principal-scroll-lift','thm:principal-trisecant','cor:principal-finite-route']:
    print('test208',x,len(gather([x])))
for k in ['thm:finite-generic-reduced','lem:finite-pair-direct','thm:weight-cover-finite']:
    route207(k)
dag207['thm:opposite-scroll-trisecant']={'thm:principal-trisecant'}
for x in ('thm:finite-generic-reduced','lem:finite-pair-direct','thm:weight-cover-finite'):
    s=set()
    q=[x]
    while q:
        p=q.pop()
        if p not in s:
            s.add(p)
            q.extend(dag207.get(p,()))
    assert not s & {'thm:finite-nineteen-excluded','lem:scroll-unique-determinant'}
    assert 'thm:principal-trisecant' in s
    TopologicalSorter({y:dag207.get(y,set()) for y in s}).prepare()
    print('short208',x,len(s))
```

```text
test208 lem:principal-scroll-lift 105
test208 thm:principal-trisecant 486
test208 cor:principal-finite-route 1554
short207 thm:finite-generic-reduced 618
short207 lem:finite-pair-direct 908
short207 thm:weight-cover-finite 932
short208 thm:finite-generic-reduced 618
short208 lem:finite-pair-direct 908
short208 thm:weight-cover-finite 931
```
