# 閉軌道の完備化と商上の交叉

[主原稿](../../sections/equivariant_orbit_completion.tex)。[商のエタール近似](../../sections/polynomial_etale_comparison.tex)と[一移動の等化子](../../sections/graded_exceptional_sources.tex)に共通する比較を、閉軌道イデアルの Rees 環から導く。[被約化後の次数上界](../../sections/polynomial_formal_fiber.tex)とは仮定を分ける。

例として二変数 x,y の重みを 1,−1 とし、商の座標を t=xy とする。原点で完備化した環は二変数の形式冪級数環であり、その有限重み和だけを取ると k[[t]][x,y]/(xy−t) が戻る。重み w の単項式は x または y の絶対値 |w| 乗に t の冪を掛けたもの。従って t の n 乗で割った後の最大次数は |w|+2(n−1)。以下はその重みごとの次元と再現に必要な次数を確認する Python 3 の有限例である。

この例で二軸の構造層の高次 Tor は変数 x の長さ一の自由分解から零となる。商の閉点へ移した環 k[x,y]/(xy) で改めて計算すると、x と y を交互に掛ける分解を y=0 の軸に制限して、正の偶数次ごとに一次元が残る。従ってファイバーでの計算には同じ底変換後の二環を比較する。

```python
# weights 1 and -1, t=xy, thickening t^n, orbit ideal (x,y)^j
for n in range(1,6):
    for j in range(1,27):
        for w in range(-12,13):
            pairs=[(a,b) for a in range(j) for b in range(j-a)
                   if min(a,b)<n and a-b==w]
            assert len(pairs)==min(n,max(0,(j+1-abs(w))//2))
    print(n, [abs(w)+2*(n-1) for w in range(5)])
```

```text
1 [0, 1, 2, 3, 4]
2 [2, 3, 4, 5, 6]
3 [4, 5, 6, 7, 8]
4 [6, 7, 8, 9, 10]
5 [8, 9, 10, 11, 12]
```
