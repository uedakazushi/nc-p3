# 接次元二の印の双線型方程式

[本文](../../sections/plane_kernel_incidence.tex) の二つの次元評価を再現する。
[四平面への射影](../../sections/finite_projected_plane_cycle.tex) の単根型と二重根型に用いる。
各方向で小行列式の消滅集合を分けた旧証明と共通なのは、四辺二式ずつの係数行列と法座標個数による分解である。
積 P Q の非消滅や方向の規格化を計算に使わない。

~~~sh
PYTHONPATH=computations python3 -P - <<'PY'
import os,subprocess
import sympy as s
from verify_plane_cycle_filtration import blocks

def joint(double):
    p,l,A,B=blocks(double)
    right=[s.Matrix.hstack(*m.nullspace()) for m in A[:2]]
    left=[s.Matrix.hstack(*m.T.nullspace()).T for m in A[1:]]+[s.eye(8)]
    def block(i,j):
        return left[i-1]*B(i,j)*right[j]
    J=s.Matrix.vstack(block(1,0).row_join(s.zeros(8,8)),
                      block(2,0).row_join(block(2,1)),
                      s.zeros(8,18).row_join(block(3,1)))
    assert J.shape==(32,26)
    piv=s.Matrix.vstack(*[J.diff(v) for v in p+l]).rref()[1]
    assert len(piv)==16
    return p+l,J[:,piv]

def pencil(M,x):
    u=(-3,-3,-3,-6,7,7,-5,4,3,0,3,1,2,3,5,-7)
    v=(-6,-5,-2,4,0,-4,4,6,0,7,6,-1,-3,2,-6,1)
    A,B=[M.subs(dict(zip(x,point))) for point in (u,v)]
    assert A.rank()==B.rank()==16
    t=s.Symbol('t')
    def determinant(offset):
        P=s.Matrix(16,32,lambda i,j:pow(offset+i,j,101))
        return s.Poly((P*(A+t*B)).det(method="domain-ge"),t,domain=s.QQ)
    assert determinant(1).gcd(determinant(17)).degree()==0

def check(double):
    y,J=joint(double)
    x=s.symbols("x1:17")
    v=J*s.Matrix(x)
    if not double:
        assert J.subs(dict(zip(y,range(1,17)))).rank()==16
        pencil(v.jacobian(y),x)
    names=','.join(map(str,y+x))
    def encode(values):
        return ','.join(str(c).replace('**','^') for c in values if c!=0)
    code=['ring R=0,('+names+'),dp;',
          'ideal I='+encode(v)+';',
          'degBound=6; ideal B=std(I); degBound=0;',
          'ideal L=std(lead(B)); dim(L);']
    if not double:
        extra=[s.prod(y)]+[s.prod(x[:i]+x[i+1:]) for i in range(16)]
        code.append('dim(std(L+ideal('+encode(extra)+')));')
    run=subprocess.run([os.environ.get('SINGULAR_BIN','Singular'),'-q'],
                       input='\n'.join(code+['quit;','']),text=True,
                       capture_output=True,check=True)
    lines=[z.strip() for z in run.stdout.splitlines() if z.strip() and not z.startswith('//')]
    assert lines==(['16'] if double else ['16','15']), (lines,run.stderr)
    print('PASS:', 'double' if double else 'simple', lines)

check(False)
check(True)
PY
~~~

`B` は標準基底の途中の元だけで足りる。各元は入力イデアルに属する。
その先頭単項式で生成するイデアルと、指定した平方自由単項式を加えたイデアルでは
次数制限を解除してから次元を計算する。出力は単根型で 16,15、二重根型で 16。
補助の行列鉛筆では二つの固定整数行列を左から掛けて同じ鉛筆を正方に圧縮し、行列式の最大公約数を取り、
無限遠は別に検査する。計算は全て有理数上であり、有理点の個数や有限体での推測は用いない。

## 三重根型との接続

三重根型は `python3 computations/verify_plane_cycle_triple.py` で重み付きの22通りと
有理数上の階数63を検査する。四つの非零位置を全て使う場合の余次元4の係数集合は
比が1と異なるとき既約である。その閉集合の一般核の改善にだけ階数63を使う。
上の二つの行列式との共通根の計算は単根型に限る。
残る上界は [点ごとの次元評価](../../sections/finite_projected_plane_cycle.tex) による。
射影四枠での上界74と一般成分の下界75を別に使う。
