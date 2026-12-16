# 六次での不変直線と被覆の二経路

[十七成分の高次数補題](../../sections/seventeen_global_cover.tex)は
[直線軌道と三割線](../../sections/sextic_line_pencils.tex)の次数差の定理を使う。
[次数分割からの証明](../../sections/quintic_septic_connection.tex)も残してある。
二つの証明は低次数の印を得る方法と交換二直線を消去する方法が異なり、
三割線定理と平面切断の障害は共通である。

## 確認する仮定

- 両側の点ファイバー条件から始める。六次の純性・種数と接次元上界により局所平面である。
  [六次の低次数の印](../../sections/sextic_canonical_test.tex)はこの段階で使え、
  [印からの自動正則性](../../sections/curve_mark_duality.tex)により全次数の仮定を満たす。
- 被覆では不変直線、平面三次、点ごとに固定された滑らかな二次曲線、接次元三を既に別に扱う。
  ここで固定長を制限して使うのは点ごとに固定されない成分だけである。
  大きい次数の成分では双対化束の次数を総和から評価する。
  不変直線の無条件の系だけが局所平面六次の全固定長と中心残余の結果を追加で使う。
- 交わらない二本が残るとき、各直線上の長さ二の接合は被約でも二重点でもよい。
  動く二点の座標は接合上の単元の乗法と一次式の零点を取る同型から得る。
  三割線が掃く二次曲面を次数四の残余全体に延ばすのは整な場合である。
  二重二次曲線では平方零の単元列、二本の交換では接合への制限のトレースを使う。
- 三割線の一般母線が長さ一で残余と交わるという結論に次数四の整性は不要である。
  接合が局所長二の場合、可逆な乗法のトレースは零にならない。

## 再現

リポジトリのルートから実行する。標数零の恒等式と依存の分離を確認する。
二点での倍率を a,b とし、二重点の場合は a+bε とする。零点への射影同型は
二次元交代行列 J を用いる。最後の四変数行列は二次曲面の方程式の Hessian である。

~~~sh
PYTHONPATH=scripts python3 -P - <<'PY'
import sympy as s
from classification_dependencies import DEFAULT_ROOT, trace
from replay_classification import jobs

a,b,c,d,x,y,z,t = s.symbols('a b c d x y z t')
J=s.Matrix([[0,-1],[1,0]])
for U,det,tr in [(s.diag(a,b),a*b,a+b),(s.Matrix([[a,0],[b,a]]),a*a,2*a)]:
    assert (J*U*J.inv()).det()==det and s.trace(U)==tr
B=s.Matrix([[a,b],[c,d]])
v=s.Matrix([x,y])
w=s.Matrix([z,t])
q=s.Matrix.hstack(B*v,w).det()
assert q.subs(dict(zip([z,t],(z*B*v))), simultaneous=True).expand()==0
assert s.expand(s.hessian(q,(x,y,z,t)).det()-B.det()**2)==0
print("PASS: two kinds of gluing and the smooth ruled quadric")

def graph(*labels):
    r=trace(DEFAULT_ROOT,labels)[0]
    assert not r['summary']['cycle']
    return set(r['nodes']),set(jobs(r))
old,first=graph('thm:sextic-three-piece-reduction','thm:sextic-plane-conic-trisecant')
new,second=graph('thm:sextic-degree-balance')
assert {'thm:sextic-conormal-trisecant','cor:sextic-plane-section',
        'thm:sextic-no-quadric'} <= old & new
assert {'thm:skew-lines-sextic-exclusion','thm:elliptic-inversion-period-one',
        'lem:nodal-trace-switch'} <= old-new
assert {'cor:sextic-low-mark','prop:sextic-ruled-trisecants',
        'lem:sextic-conic-gluing'} <= new-old
assert not {'thm:planar-six-fixed','lem:sextic-central-residual',
            'thm:seventeen-global-cover','thm:sextic-three-piece-reduction'} & new
print("PASS: sextic routes",len(old),len(new),len(old&new))
print("job groups",len(first),len(second),len(first&second))
PY
~~~

依存走査は明示参照と台帳に限る。両方から到達する結果の正しさや、
別の次数での依存の有無をこの走査だけで判定しない。
