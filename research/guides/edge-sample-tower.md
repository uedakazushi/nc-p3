# 消去を要しない同型判定の標本

[主原稿](../../sections/edge_sample_tower.tex)。[十一次判定](edge-eleven.md)の標本を指定する。選択前に多項式空間の全係数を展開しなくてよい。確定的な方法の体拡大次数は極めて大きい。

- 固定された組では十一乗の像と補助行列の線型空間を結ぶ。全組共通の場合は第一文字の枠を入力に吸収し、共通の方向微分の像を二つ結ぶ。
- 共通の塔は有理数上の射影閉集合から構成する。入力が標本と同じ代数的数を含んでも共通判定が使える。固定組の短い塔では係数体の代数的定数拡大を無視できない。
- 拡大次数は各段で固定組の有理係数例ですでに139ビット、全組共通で2134ビットの整数になる。実際の比較では整数標本から得た候補を直接、元の一辺の式に戻して検証できる。候補の検証だけから解集合の尽性を結論しない。
- 整数の無作為標本では余分な判定式を捨てない。各変数を独立に選ぶ。固定用33標本では17式、共通用110標本では94式が残る。

Python 3 の整数計算で射影次元、次数上界と拡大次数のビット数、標本数、失敗確率の二進指数を表示する。小さい三進例は斉次性を使った指数符号化だけの照合である。

```python
from math import comb
m=24*12**23-1
bounds=[(31,11**15,33,187),(91,(7**255*12**75*comb(45,15))**2,110,248)]
for r,D,n,e in bounds:
    num=D*comb(n,r)*12**(n-r)
    assert num*2**e<2**(128*(n-r))
    assert num*2**(e+1)>=2**(128*(n-r))
    print(r+1,D.bit_length(),(m*D+1).bit_length(),n,e)
# Reduced radix-3 check with homogeneous degree 2, three variables per block.
codes=[a+3*b+9*j for a in range(3) for b in range(3-a) for j in range(3)]
assert len(set(codes))==len(codes)==18 and max(codes)<3**3
print('radix check OK')
```

```text
32 52 139 33 187
92 2047 2134 110 248
radix check OK
```
