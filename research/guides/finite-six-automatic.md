# 有限四辺の両端と全候補の判定

[主原稿](../../sections/finite_six_automatic.tex)。Python 3 の assert を有効にして下記を実行する。二次数ごとに外次数、コホモロジー次数、次元を表示し、Euler式、二始点の被覆、逆対合の伝播と行列の大きさを確認する。

- [有限四辺の一組判定](../../sections/finite_cubic_automatic.tex)で二次数 (1,1) の外次数5と6の最高コホモロジーが消えるという記述を訂正した。16次元から6次元への写像は関係の包含の双対で全射である。全次数零の項が残るが、制限の核には影響しない。非被約でも同じである。
- 長さ6の位置3では三文字の評価が単射とは限らない。[五次の結果](../../sections/finite_quintic_exactness.tex)と左右の Euler 式により、第三微分の階数を70と確認した側では六次の超過が五次の超過の少なくとも5/2倍となる。左係数で四始点、右係数で指定二始点の階数を検査する。
- [逆対合](../../sections/central_homotopy_determinant.tex)では長さ6の残る二始点を先に標準次元と置かない。長さ7の全射から、次元の入れ替わる二つの単射を導く。
- [正次元辺](endpoint-positive.md)と[有限両対称](binary-seven-overlap.md)には別の判定を用いる。新しい上界39は経路空間の長さである。bar の対角集中だけで十分とは主張しない。

```python
from math import comb
def coh(n):
    if n>=0:return [(0,comb(n+3,3))]
    if n<=-4:return [(3,comb(-n-1,3))]
    return []
for a,b in [(1,1),(1,2),(2,2)]:
    t=[(j,u+v,x*y*comb(6,j)) for j in range(7)
       for u,x in coh(a-j) for v,y in coh(b-j)]
    assert all(i==0 or i==6 and j in [5,6] for j,i,c in t)
    rank=sum((-1)**j*c for j,i,c in t if i==0)
    print(a,b,t,rank)
    assert rank=={(1,1):10,(1,2):16,(2,2):19}[a,b]
    assert sum((-1)**(j+i)*c for j,i,c in t)==20
h=[comb(n+3,3) for n in range(8)]
for n in [5,6]:
    assert sum((-1)**j*comb(4,j)*h[n-j] for j in range(5))==0
assert 4*h[3]-h[2]==70
assert 2*(4*4-6)==5*4
for p in range(4):
    assert {(p+a+b)%4 for a in [0,2] for b in [0,1]}==set(range(4))
    known={p}
    for _ in range(2):
        seven=known|{(i-1)%4 for i in known}
        inject=seven|{(i+1)%4 for i in seven}
        known|={i for i in inject if (i+2)%4 in inject}
    assert len(known)==4
assert [h[n]-4*h[n-4] for n in range(4,8)]==[31,40,44,40]
print(h,comb(7,3),84+50+10,44+2*10)
```

```text
1 1 [(0, 0, 16), (1, 0, 6), (5, 6, 6), (6, 6, 16)] 10
1 2 [(0, 0, 40), (1, 0, 24), (6, 6, 4)] 16
2 2 [(0, 0, 100), (1, 0, 96), (2, 0, 15), (6, 6, 1)] 19
[1, 4, 10, 20, 35, 56, 84, 120] 35 144 64
```
