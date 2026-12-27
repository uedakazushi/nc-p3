# 五中心を使う内部次数の上界

[証明](../../sections/five_central_bar.tex)では、五つの四次中心元の商が長さ12で消え、
それらに多項式関係がある場合を扱う。30節点四次三様体型の有限辺部分で四次中心が五次元なら、
bar検査を通る点での多項式関係は閉条件で取得できる。
[三検査の開集合](../../sections/finite_failure_purity.tex)の第三検査はこの議論には不要である。

下の Python 3 の整数演算は、第二頁の位置 (4,j) からの全出射、
逆順で同じ全次数に現れ得る位置、五変数の最上段の左ソクルを確認する。
need[1] は二次表示で自動的に満たす。最後の行は全四頂点での標準級数に
(1−z⁴)⁵ を掛けた係数である。多項式となることは本文の恒等式による。
表の検算と、ホモロジーの消滅や中心元の存在の証明は区別する。

```python
from math import comb
limit={2:17}
for j in (2,3,4):
    limit[j+1]=limit[j]+11+2
need={p:0 for p in range(1,5)}
for j in (2,3,4):
    for d in range(4*j,limit[j]+1):
        for s in range(d,d+12):
            for r in range(2,5):
                u=j+r-1
                assert u>5 or s+r<=limit[u]
            for p in range(5):
                v=4+j-p
                if 0<=v<=5:
                    assert 1<=p<=4
                    need[p]=max(need[p],s+4-4*v)
need[4]=max(need[4],limit[5]-20+11+4)
assert need=={1:12,2:25,3:38,4:51}
print(limit,need)
def h(i):
    return 4*comb(i+3,3) if i>=0 else 0
a=[sum((-1)**j*comb(5,j)*h(n-4*j) for j in range(6)) for n in range(52)]
assert not any(a[17:]) and a[16]!=0 and sum(a)==0 and h(16)==4*969
print(a[:17])
```

```text
{2: 17, 3: 30, 4: 43, 5: 56} {1: 12, 2: 25, 3: 38, 4: 51}
[4, 16, 40, 80, 120, 144, 136, 80, 0, -80, -136, -144, -120, -80, -40, -16, -4]
```
