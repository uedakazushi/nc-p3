# 全安定点の忘却射と有限打切り

[主原稿](../../sections/stable_graded_jets.tex)。安定性は四位置側で課す。切片上の固定部分を先に定め、被約商の場合は根基を取った後に打ち切る。次は Python 3 の整数演算だけで群の位数候補を列挙する。各基本可換部分群の階数が一以下のとき、二部分群の位数は高々32、奇Sylow群は位数16以下の巡回群である。各奇素数ごとに Sylow 数と共役像の位数の全候補を表示する。616 と630 は元の個数から除かれ、720 は九巡回の正規化群を使って処理する。出力は必要条件の通過を表す。

```python
from math import prod
from itertools import product
for i,j,k,l,m,n in product(range(6),range(3),*[range(2)]*4):
    a=[2**i,3**j,5**k,7**l,11**m,13**n]
    N=prod(a)
    if N<=576 or N>768:continue
    opts=[]
    for p,P in zip([2,3,5,7,11,13],a):
        if p==2 or P==1:continue
        L=[]
        for h in range(1,N//P+1,p):
            if N%(P*h):continue
            c=N//h//P
            for e in range(1,5):
                if (p-1)%e or c%e:continue
                r=c//e
                if any(r%q==0 and q*P>16 for q in [2,3,4,5,7,11,13]):continue
                L.append((h,e))
        if not L:break
        opts.append((p,L))
    else:print(N,opts)
```

```text
630 [(3, [(70, 1)]), (5, [(21, 1), (21, 2), (126, 1)]), (7, [(15, 3)])]
616 [(7, [(22, 2)]), (11, [(56, 1)])]
720 [(3, [(40, 2)]), (5, [(6, 4), (16, 1), (36, 2), (36, 4)])]
```
