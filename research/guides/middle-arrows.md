# 中央対合の縮小

[全入力の分岐](../../sections/positive_rank_recognition.tex)で四辺有限、両対称化できない標準有限Frobenius窓に限る。
[三十五方向](../../sections/finite_rank_recognition.tex)の各方向で[中央一次数の対合](../../sections/middle_relation_test.tex)を使う場合の追加手段である。
経路長は6以下のまま。[従来の方程式](../../sections/finite_middle_pairing.tex)は有理演算で440変数以下となる。
[矢の部分空間](../../sections/middle_arrow_subspaces.tex)では代数閉包での補助探索を許す。射影直線なら222変数、射影平面なら164変数で足りる。後者は主小行列だけを調べる検査ではない。

- 標準複体から分数体上で矢の比が斜体を生成する。最小増分の部分空間と反対側の直交空間を比較して、長さ5から6で全矢の像の次元減少を3以下に抑える。
- 二本商で一次関係がある場合は重複度一と中心作用を使う。一次関係がない場合は次の位置への帰納か、第二の点の固定による。三本商は点を固定し、中心四元で切った後は長さ4で消える。
- 判定時に正則性を仮定しない。必要な上界を破れば当該方向を棄却し、残りの方向を試す。合格には全方程式と可逆性、低次ソクルと第三ホモロジーも必要である。

## 上界と有理例

以下の前半は各段の追加数を合計する全整数選択で、費用零の一増分を残りに充てる。
後半は有理Walsh標本の零方向で、四本の座標矢を順に試し、最初の使える核ベクトルを取る。
各段の全ての従属を使い、残る変数の数を有理数上で求める。例では座標矢で進めるが、全候補での保証は本文の探索を要する。
対合自体の復元と長さ12との比較は既存の verify_finite_middle_pairing.py による別検査である。従来の判定器とその実装を保持する。

~~~sh
PYTHONPATH=computations python3 -P - <<'PY'
from math import comb
from itertools import product
from finite_middle_pairing import (I, Paths, fmpq_mat as M, small_cut,
    middle_data, maps, kernels, combine, stack, pivots)
from verify_finite_rank_recognition import walsh_sample
from finite_rank_recognition import sparse, sp
h=[sum(sum(w)==n for w in product(I,repeat=4)) for n in range(13)]
assert [sum(h[i::4]) for i in I]==[64]*4
assert h[1:7]==[4,10,20,31,40,44]
for s,bound in [(1,222),(2,164),(3,164)]:
    costs=[(44*l+10*a+4*b,l,a,b) for l in range(3//s+1)
           for a in range(14) for b in range(21) if 4*l+3*a+2*b<=40]
    print(s,max(costs),flush=True)
    assert max(costs)[0]==bound
w=walsh_sample()
edges=[]
for _ in I:
    edges.append([sparse(c) for c in w.columnspace()])
    w=sp.Matrix(16,16,[w[64*(i%4)+i//4] for i in range(256)])
paths=Paths(edges)
assert all(paths.check(n,comb(n+3,3)) for n in range(1,6))
centers=paths.center()
assert len(centers)==5
cut=small_cut(edges,[[z[p] for z in centers[1:]] for p in I])
for p in I:
    A,B=maps(middle_data(cut,p))
    H=[]; steps=[]
    for _ in range(40):
        c=40-len(H)
        if not c: break
        Q=kernels(M(H),M).transpose() if H else M([[int(i==j) for i in range(40)] for j in range(40)])
        T=[Q*a for a in A]
        d=stack(T,M).rank()
        assert c-d<=3
        x=next(M([col]).transpose() for t in T for col in kernels(t,M).transpose().tolist()
               if any(a*M([col]).transpose() for a in T))
        block=M(H+[(a*x).transpose().tolist()[0] for a in A]).transpose()
        dep=kernels(block,M).transpose().tolist()
        r=4-len(dep)
        cost=44-stack([combine(z[-4:],B) for z in dep],M).rank()
        assert 1<=r<=3 and cost<=[None,0,4,10][r]
        rows=block.transpose().tolist()
        H=[rows[i] for i in pivots(block)]
        steps.append((r,cost))
    assert len(H)==40
    print(p,[sum(r==i for r,_ in steps) for i in (1,2,3)],sum(n for _,n in steps),flush=True)
print("Middle widths verified")
PY
~~~
