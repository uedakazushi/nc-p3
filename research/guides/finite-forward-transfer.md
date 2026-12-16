# 有限辺から隣辺へ

[片側伝播と逆判定](../../sections/finite_forward_transfer.tex)は四位置の二つの切断が階数6のときの命題。
出発辺を0とする。二位置先の第一評価の全点階数が3以上なら、辺1が有限である。
逆には辺0の純関係排除と位置3の縮約の単射を課す。辺1の純関係排除は結論である。
四辺の有限性と全次数正則性は別に判定する。

[多重点条件](../../sections/finite_edge_symbolic_powers.tex)の修正は、一般の六関係での直線の互いに素性と支配性に関わる。
標準正則窓では純関係がない。二窓の直線判定は初めから両辺でこの仮定を置いている。
次は例と添字の検算で、全パラメーターの証明は上の原稿にある。
有理数体での生成済み六式に対し二方法で有限性を確認する。二直線に制限した式の階数は各4。
続いて二例の正逆順で四始点を検査する。各列は辺の有限性と第一評価の三次式空間の次元。

リポジトリのルートで以下を qc19.py として一時ディレクトリに置き、
PYTHONPATH=computations python3 -P /tmp/qc19.py で実行する。

~~~python
from random import Random
from itertools import product
import sympy as s
from finite_rank_recognition import sparse,finite_edge,finite_edge_by_minors,evaluation_cubics
from verify_opposite_minor_spaces import family,normal_form_tensor,symmetric_sample
m=s.zeros(6,16)
m[0,0]=m[1,5]=m[1,3]=m[2,10]=m[2,1]=1
rng=Random(19)
for i,j in product(range(3,6),range(16)):
    m[i,j]=rng.randrange(-2,3)
assert m.rank()==6
r=[sparse(m.row(i)) for i in range(6)]
assert finite_edge(r) and finite_edge_by_minors(r)
for i in (1,2):
    assert m[:,[4*k+j for k in range(4) if k not in (0,i) for j in range(4)]].rank()==4
print('PASS crossing secants')
def test(w):
    rr=[]
    for j in range(4):
        assert w.rank()==6
        rr.append([sparse(c) for c in w.columnspace()])
        w=s.Matrix(16,16,[w[64*(i%4)+i//4] for i in range(256)])
    finite=[finite_edge(x) for x in rr]
    ranks=[evaluation_cubics(x).rank() for x in rr]
    for i in range(4):
        if finite[i] and ranks[(i+2)%4]==20:
            assert finite[(i+1)%4]
            assert (ranks[(i+3)%4]==20)==all(finite)
    print(finite,ranks)
raw=normal_form_tensor(*family(1))
w=s.Matrix(16,16,[raw.get(i,0) for i in range(256)])
for a in (w,symmetric_sample()):
    test(a)
    test(s.Matrix(16,16,[a[64*l+16*k+4*j+i] for i,j,k,l in product(range(4),repeat=4)]))
~~~

~~~text
PASS crossing secants
[False, True, True, False] [19, 20, 20, 20]
[True, True, False, False] [20, 20, 20, 19]
[True, True, True, True] [20, 20, 20, 20]
[True, True, True, True] [20, 20, 20, 20]
~~~
