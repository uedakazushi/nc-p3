# 一辺の対合と対称群の次元

[十三母数の証明](../../sections/nontrivial_inertia.tex)。
一辺の行列 J の階数上界は 30節点四次三様体型の一般点から全点に延びる。
二重化の長さや点対応の次元を特殊化の前後で等しいとはしていない。
[転置の曲面](../../sections/finite_transpose_edge_surfaces.tex)での外積の列、補間、終結式を同じまま使い、
関係を対角二ブロックと非対角二ブロックに分ける。

## 関連する旧証明の訂正

[十五支持点](../../sections/finite_seventeen_site_pencils.tex)の cor:fifteen-five-double-reduced-marks
では、切断の被約性には全十五支持点を扱う cor:fifteen-curvilinear-reduced-finite を用いる。
従来の「前系」は非曲線状の局所因子を持つ場合を指しており、五つの二重点には使えなかった。
これで被約性を起点に五二重点の印数、割線配置の順で進める。
非曲線状の場合から割線配置の平方比較を参照しても、この三結果の間の循環は生じない。
周期二の素因子の必要条件は二つの切断の微分から直接導く。十五支持点での分類を仮定しない。

## 再現

Python 3.12.14、python-flint 0.9.0。次のブロックを /tmp/balanced72.py に保存し、
リポジトリ直下で `PYTHONPATH=computations python3 -P /tmp/balanced72.py points sa sb mixed` を実行する。
二つの計算コードのハッシュを確認後、曲面の関数をメモリ内でのみ変更する。
points は五つの独立な関係基底の階数検査、sa と sb は直線を加える平面と超平面を動かす平面、
mixed は二つの直線の積である。sa は最初の五行を正二本・負三本に、
sb は七行を正四本・負三本に、mixed は動く二対と固定二対をそれぞれ正負二本ずつにする。
Grassmann 多様体の積で因子を交換する基底変更によって残る二平面も扱える。
行列式は二つの射影直線の積上では双次数 (135,135)、平面上では次数 135。
終結式の次数はそれぞれ 36450、18225 以下であり、有限体の非零元数 65536 より小さい。
無限遠の検査と有限部分の二つの終結式を併用し、有限体上の有理点を越えて共通零点を排除する。
素数は一つで十分であり、標数零での下界は射影的な閉集合の特殊化から得る。
出力の初めの五行は分割の大きい側二つ、正の関係の次元、階数である。

```python
import verify_transpose_edge_surfaces as s
from inspect import getsource
from random import Random
from flint import nmod_mat
from hashlib import sha256
from pathlib import Path
assert __debug__
assert sha256(Path(s.__file__).read_bytes()).hexdigest()=='aca36d0ed555034285dbfb307d3dcc897165c554515fc2149bd87107087a7d05'
assert sha256(Path(s.jet.__file__).read_bytes()).hexdigest()=='5cf5ba57cc6e41878c28efaeac5277375f6b6defe5a0c5efacc36586d0c7894b'
P=s.P
assert P==65537
def block(r,sign,l=2,h=2):
 return [[r.randrange(P) if ((i<l)==(j<h))==(sign==1) else 0 for j in range(4)] for i in range(4)]
def points():
 for l,h,a in [(3,3,4),(3,2,3),(2,3,3),(2,2,2),(2,2,4)]:
  r=Random(2074)
  edge=[block(r,i,l,h) for i in [1]*a+[-1]*(6-a)]
  assert nmod_mat([[x for row in m for x in row] for m in edge],P).rank()==6
  rank=s.jet.jet_matrix(edge).rank()
  assert rank>=219
  print(l,h,a,rank,flush=True)
s.sample=block
b=getsource(s.surface)
assert b.count('rows = ')==3
for a,c in [('(3 if mode == "sa" else 4)','2'),('(2 if mode == "sa" else 1)','3'),('[1] * 5 + [-1] * 2','[1] * 4 + [-1] * 3'),('1, 1, -1, -1, 1, 1, 1, -1','1, 1, -1, -1, 1, 1, -1, -1')]:
 assert a in b
 b=b.replace(a,c)
exec(b,vars(s))
import sys
if __name__=='__main__':
 for a in sys.argv[1:]:
  if a=='points':points()
  else:s.check(a)
```

```text
3 3 4 223
3 2 3 223
2 3 3 224
2 2 2 224
2 2 4 224
sa 0 224
sa 1 224
sa 2 224
boundary gcd degree 0
degree 18225
degree 18225
gcd sa 0
sb 0 224
sb 1 224
sb 2 224
boundary gcd degree 0
degree 18225
degree 18225
gcd sb 0
mixed 0 224
mixed 1 224
mixed 2 224
mixed 3 224
boundary gcd degree 0
degree 36450
degree 36450
gcd mixed 0
```
