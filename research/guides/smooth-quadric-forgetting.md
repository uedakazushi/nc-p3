# 二次曲面近傍の通常商と忘却射

[主原稿](../../sections/smooth_quadric_forgetting.tex)。[横断表現](smooth-quadric-slice.md)上で一巡回を固定する対を求める。商の生成元と通常表示の分類は主原稿を参照。次は Python 3 と SymPy で有理数上のイデアルの等式を検査する。第二表示では二つの積の名を交換する。分岐上は積の共通値 a が零と単元の場合を分け、補助変数で局所化してから消去する。

```python
import sympy as sp
a,b,w,p,B,h,r,s,t,v = sp.symbols('a b w p B h r s t v')
def eliminate(vars,eqs,k):
    G=sp.groebner(eqs,*vars,order='lex')
    return [g for g in G if not set(vars[:k]).intersection(g.free_symbols)]
def same(vars,L,R):
    assert sp.groebner(L,*vars,order='lex')==sp.groebner(R,*vars,order='lex')
for e in [-1,1]:
    E=eliminate([b,p,w,B,h,r,s],[b*p-1,r-e*w**2,B-b**2-p**2,
              h-w*(b-p),(b**2+1)*s],3)
    same([B,h,r,s],E,[h**2-e*r*(B-2),(B+2)*s])
E=eliminate([b,p,v,r],[b*p-1,v-b-p,(b**2-1)*r],2)
same([v,r],E,[r*(v**2-4)])
s0=[h**2+r*(B-2),(B+2)*s,t**2,t*(r-s),(r-s)**2]
Z=eliminate([r,s,B,h,t],s0+[r+s],2)
same([B,h,t],Z,[h**4,t*h**2,t**2,(B+2)*h**2])
# r+s=2a, a invertible
F=eliminate([p,s,r,B,h,t,a],s0+[r+s-2*a,p*a-1],3)
same([B,h,t,a],F,[B+2,(h**2-4*a)**2,t*(h**2-4*a),t**2])
print('PASS: both reflection charts, exchange chart and both branch fibres')
```

```text
PASS: both reflection charts, exchange chart and both branch fibres
```
