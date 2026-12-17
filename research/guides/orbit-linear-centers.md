# 軌道特殊化を保つ一般の線型射影

[本文](../../sections/orbit_linear_centers.tex)で扱う出力は、行列の変数を残した一次式の列である。
一度の評価値の列だけを同型不変量とするわけではない。
[次数](orbit-degree-bounds.md)を揃えた消滅式の核を比較する。
添字付きでは一辺の十二次式の係数に対する一般の一次式32個が必要十分。
通常では最高直線に対する一般の一次式の必要数は26以上33以下。
任意に選んだ特殊な中心を含む最小性や、区分的なスカラー座標数とは区別する。

1. 入力は全AS点で、源軌道の閉包にある非AS点も射影前の比較に含める。
   目標が軌道境界に含まれないのに射影後に含まれる場合、目標軌道を支配する対応を取る。
   交点が動けば独立な二点の条件が余分となる。この次元比較には両軌道の代表を動かす。
2. 交点を固定する場合は、両軌道を固定した許容中心点集合の既約成分と
   目標軌道の錐接空間を比較する。添字付きの最大軌道次元15では商への階数が1以下となる。
   それより小さい軌道では [正次元安定群の母数](graded-positive-modality.md)を使う。
3. 一次式の存在と停止探索の証明であり、整数係数の具体的な組を探索したものではない。
   下界には多項式窓と同じ像を持つ一般の安定点による反例を使う。

## 有限検算

次を Python 3 で実行する。最初に錐接空間の交叉の上下界の差の最小値を各軌道次元で求める。
次に二十次元表現の重複度を検査する。長さ3以下で幅4以下の全分割 p と
補分割 q について、斜形 (4,4,2,2)/p を上の行から右から左に埋める。
各行は左から弱増加、各列は上から狭義増加、内容 q の各接頭語の個数が分割となる全てを数える。
最後に中心が自明で次元35未満の最高重みを検査する。各成分が4以上なら
次元公式の単調性から既に35以上なので範囲は尽きている。

```python
def parts(n,m,l=4):
 if not l:
  if n==0: yield ()
  return
 for i in reversed(range(min(m,n)+1)):
  for q in parts(n-i,i,l-1):
   yield (i,)+q
def lr(p,q,r):
 if any(i>j for i,j in zip(p,r)):return 0
 cells=[(i,j) for i in range(4) for j in reversed(range(p[i],r[i]))]
 def go(t,v,c):
  if t==len(cells):return 1
  i,j=cells[t]
  return sum(go(t+1,v|{(i,j):a},[b+(a==k) for k,b in enumerate(c)]) for a in range(v.get((i-1,j),-1)+1,v.get((i,j+1),3)+1)
              if c[a]<q[a] and (not a or c[a]<c[a-1]))
 return go(0,{},[0]*4)
from fractions import Fraction as F
def bound(d,l):
 return max(1+d*max(F(l-4,20),F(l,35)),
            (d+1)*max(F(l-3,20),F(l+1,35)))
for d in range(7,15):
 t=7 if d==14 else 6 if d>=12 else 5
 vals=[(d+l-15-bound(d,l),l) for l in range(17-t,17)]
 print(d,min(vals))
 assert min(vals)[0]>0
for n,expected in [(6,[1,0,0,2,1]),(5,[0,1,1,1])]:
 seq=sorted(parts(n,4,3), key=lambda p:(p[2]>0,-p[0],-p[1]))
 if n==5:seq=sorted(seq,reverse=True)
 row=[lr(p+(0,),tuple(4-x for x in p[::-1])+(0,),(4,4,2,2)) for p in seq]
 print(seq,row)
 assert row==expected
small=[]
for a in range(4):
 for b in range(4):
  for c in range(4):
   if (a+2*b+3*c)%4:continue
   num=(a+1)*(b+1)*(c+1)*(a+b+2)*(b+c+2)*(a+b+c+3)
   if num<35*12:small.append((a,b,c,num//12))
print(small)
assert small==[(0,0,0,1),(0,2,0,20),(1,0,1,15)]
```

```text
7 (Fraction(1, 5), 12)
8 (Fraction(4, 5), 12)
9 (Fraction(7, 5), 12)
10 (Fraction(2, 1), 12)
11 (Fraction(13, 5), 12)
12 (Fraction(14, 5), 11)
13 (Fraction(17, 5), 11)
14 (Fraction(15, 4), 10)
[(4, 2, 0), (3, 3, 0), (4, 1, 1), (3, 2, 1), (2, 2, 2)] [1, 0, 0, 2, 1]
[(4, 1, 0), (3, 2, 0), (3, 1, 1), (2, 2, 1)] [0, 1, 1, 1]
[(0, 0, 0, 1), (0, 2, 0, 20), (1, 0, 1, 15)]
```
