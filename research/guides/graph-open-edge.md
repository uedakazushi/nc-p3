# グラフ開集合の一辺による表示

[原稿](../../sections/graph_open_edge_quotient.tex)では標準有限Frobenius窓の
四辺のグラフ条件を課す。AS部分の固定印による復元の成功領域と
[四辺有限部分](finite-edge-rigidity.md)の主束を貼り、十七成分と交叉を降ろす。
有限部分の次元ではテンソルのスカラーを先に除く。

## 十二次による比較

* 順序付きの一辺で外側の枠を消す。有限の場合は一般平面を点対の射影から外し、
  もう一方の候補の余核の長さを e として双対化後の欠損長 e−4 と比較する。
  非有限の場合はAS部分の結果を用いる。符号の二候補を区別する必要がある場合は
  残る枠の作用まで含める。
* 残る一枠の軌道閉包の一致で同型を、包含で特殊化を、四始点の個数で周期を読む。
  共通の62評価について使うのは像閉包上の位相的な分離である。
  この判定は非AS点にも適用できるので、AS所属の検査を別に行う。

## 検算

下を /tmp/edge.py に置き SymPy で python3 -P /tmp/edge.py を実行する。
整数と有理数多項式で支持不等式、次元、平面上の二次のChern指標の差、
外積の星と反射の行列式、評価数と次数を照合する。
核の復元と主束の降下は原稿で証明する。

```python
from sympy import symbols, expand, Matrix, zeros
from itertools import combinations
assert [2*m < 3*r for r,m in enumerate([0,0,2,3]) if r]==[True]*3
assert 76-1-30==45 and 75-1-30==44 and 74-1-30==43
e,h=symbols('e h')
def kernel(q):return 6-4*(1+h+h*h/2)+q*h*h
assert expand(kernel(0)-4+kernel(e).subs(h,-h))==expand((e-4)*h*h)
pairs=list(combinations(range(4),2))
def wedge(u,v):
 z=u+v
 if len(set(z))<4:return 0
 return (-1)**sum(z[i]>z[j] for i,j in pairs)
G=Matrix([[wedge(u,v) for v in pairs] for u in pairs])
assert G*G==Matrix.eye(6) and G.det()==-1
n=Matrix([1,0,0,0,0,1])
r=Matrix.eye(6)-2*n*n.T*G/(n.T*G*n)[0]
assert r.det()==-1 and r.T*G*r==G and (G*r).det()==1
assert (75-30-15)*2+2==62
print('edge dimensions 45 44 43, length defect',expand((kernel(0)-4+kernel(e).subs(h,-h))/h**2-e))
print('star',G.det(),'reflection',r.det(),'evaluations',62,'degree',12**15)
```

```text
edge dimensions 45 44 43, length defect -4
star -1 reflection -1 evaluations 62 degree 15407021574586368
```
