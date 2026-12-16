# 点列中の完備曲線による認識

[本文](../../sections/complete_path_curve.tex) は標数零の代数閉体上で、二切断階数6から始める。点対応の全成分の決定、三次・四次交差の計算、有限 Frobenius 性を前提にしない。

* まず完備整曲線上で連続する14位置の点を与え、各対の六関係と両方向の評価階数3を曲線の全点で確認する。等次数の8位置でもよい。周囲で評価階数が落ちないことは結論である。閉じた周期軌道であることは求めない。
* 5位置で順に a,b,c,d,e と書く。仮に第一辺で評価階数が落ちる点 x があると、b がその評価像を消すことはない。従って x,c で縮約した値は次数差が非正の直線束と定ベクトルの積になる。曲線上の c への共通制限核の次元が高々1であるため、x の前点に d が現れ、同時に x での逆向き階数が2以下となって矛盾する。
* 三階差の式で四つの開始位置を選ぶ。全点の評価条件から [二切断の判定](../../sections/graph_cubic_automatic.tex) で有限窓を復元し、[正次元の判定](../../sections/positive_rank_recognition.tex) が全次数を保証する。後者では純次数5で局所完全交叉、6で低次の印、7で三文字の可換性を使う。全AS点の [十七成分被覆](../../sections/seventeen_global_cover.tex) にはさらに各型の所属証明が要る。
* 逆向きには一次元の場合の総次数上界と、平面・二次曲面の超平面束の次数保存を使う。非被約の点対応でも被約曲線を選べる。完備曲線が見つからなかったというだけで有限辺を棄却できない。未知入力一般の判定には既存の階数法が使える。

## 厳密検算

リポジトリ直下で実行する。二階差の両符号について係数恒等式を照合し、有理数体で可換窓の直線・平面二次・空間三次と量子窓の直線を検査する。
各対で核の同定、両側の三次小行列式に座標の純冪が非零係数であることを確認するので、代数閉包上の無限遠も含む。
量子例の四移動後の座標は [35s/1287,t,0,0] となる。最後に有限辺も含む既存テストで交差の直接計算と照合する。

~~~sh
PYTHONPATH=computations python3 -P - <<'PY'
import sympy as S
from itertools import combinations
from verify_positive_rank_recognition import skew
from finite_rank_recognition import recognize
a,b,h=S.symbols('a b h')
for sign in [1,-1]:
    # Read in the direction with n[6] >= n[7]. Here b >= 0, h >= 0.
    n=[a-(i-6)*b+sign*h*(i-6)*(i-7)/2 for i in range(14)]
    for i in range(11):
        assert S.expand(n[i+3]-3*n[i+2]+3*n[i+1]-n[i])==0
    for j in (range(2,6) if sign==1 else range(8,12)):
        assert S.expand(n[j-1]-n[j]-b-sign*(7-j)*h)==0
        m=S.expand(n[j-1]-3*n[j]+n[j+1])
        assert S.expand(m+n[j]-sign*h)==0
        if sign==1:
            assert S.expand(m+n[j+2]+2*b+2*(5-j)*h)==0

s,t=S.symbols('s t')
def verify(w,degree,quantum):
    assert recognize(w,as_only=True) is True
    edges=[]
    for i in range(4):
        edge=[r.reshape(4,4) for r in w.columnspace()]
        assert len(edge)==6
        edges.append(edge)
        w=S.Matrix(16,16,[w[64*(k%4)+k//4] for k in range(256)])
    p=S.Matrix([s**(degree-j)*t**j if j<=degree else 0 for j in range(4)])
    initial=p
    for i in range(13):
        R=edges[i%4]
        M=S.Matrix.vstack(*(p.T*r for r in R))
        line=M.nullspace()
        assert len(line)==1
        q=S.simplify(line[0]*t**degree/line[0][degree])
        if quantum:
            assert q[0].subs({s:1,t:1})!=0 and list(q[1:])==[t,0,0]
            assert S.cancel(q[0]/s).is_Rational
        else:
            assert p==q
        assert (M*q).applyfunc(S.expand)==S.zeros(6,1)
        for mat in [M,S.Matrix.vstack(*((r*q).T for r in R))]:
            for u in [s,t]:
                assert any(S.cancel(mat.extract(rows,cols).det()/u**(3*degree))
                           .is_nonzero is True and
                           S.cancel(mat.extract(rows,cols).det()/u**(3*degree)).is_Rational
                           for rows in combinations(range(6),3)
                           for cols in combinations(range(4),3))
        if i==3 and quantum:
            assert q!=initial
            print('after four shifts',list(q))
        p=q
    print('verified',degree,quantum)
for degree in [1,2,3]:
    verify(skew([[1]*4 for i in range(4)]),degree,False)
verify(skew([[1,3,5,7],[1,1,11,13],[1,1,1,17],[1]*4]),1,True)
print('PASS: complete path curves')
PY
python3 computations/verify_positive_rank_recognition.py
~~~
