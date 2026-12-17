# 全入力共通の二次曲線による判定

[主原稿](../../sections/edge_quadratic_queries.tex)。[各一点からの次数と所属式](edge-single-arc-norm.md)を使う。以下は Python 3 と SymPy による有理数上の動作確認である。入力との間で射影値が一致する場合、直線のままでは節点三次曲線での検査の解次元が9となる。両端を固定した二次曲線では解次元は1に戻る。小行列の階数の検査を省いて任意に選んだ解を評価してはいけない。

有理四次曲線のアフィン錐では両端の座標を a,b とする。初期点からの変化量は a−1,b−1 であり、第一の中間座標 u は初期値1の枝で u⁴=a³b を満たす。原点への特殊化での位数4は零ファイバーの長さ5と異なる。全成分に対する共通の整数組の選択では、このような標本だけでなく、採用と分離および接錐の条件を全入力で検査する。具体的な四十六組を列挙済みとはしていない。

```python
import sympy as S
t,Y=S.symbols('t Y')
def certificate(d,series):
    n=2*d*d
    cols=[t**i*Y**j for j in range(d+1) for i in range(2*(d-j)+1)]
    assert len(cols)==(d+1)**2
    powers=[S.Poly(1,t)]
    for j in range(d):
        powers.append((powers[-1]*S.Poly(series,t)).rem(S.Poly(t**(n+1),t)))
    mat=S.Matrix([[powers[j].nth(l-i) if l>=i else 0
                  for j in range(d+1) for i in range(2*(d-j)+1)] for l in range(n+1)])
    ker=mat.nullspace()
    if len(ker)>1:
        print('reject',len(ker))
        return None
    v=ker[0]/ker[0][-1]
    return S.Poly(sum(a*b for a,b in zip(v,cols)),t,Y)
def order(H,value):
    return min(m[0] for m in S.Poly(H.as_expr().subs({t:1,Y:Y+value}),Y).monoms())
assert certificate(3,0) is None
b=t*(t-1)
x=0
for i in range(1,19):
    x-=S.expand(x*(x-1)**2-b**2).coeff(t,i)*t**i
H=certificate(3,x)
assert H==S.Poly(Y*(Y-1)**2-b**2,t,Y)
print('node',order(H,1),order(H,2))
a=1-t+t*(t-1)
b=1-t+2*t*(t-1)
u=S.series(a**S.Rational(3,4)*b**S.Rational(1,4),t,0,33).removeO()
H=certificate(4,u-1)
assert H==S.Poly((Y+1)**4-a**3*b,t,Y)
print('cone',order(H,-1))
```

```text
reject 9
node 2 0
cone 4
```
