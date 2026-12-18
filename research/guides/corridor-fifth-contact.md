# 五重接触と三次列の四配置

[主原稿](../../sections/corridor_fifth_contact.tex)。下記を /tmp/fifth.py に保存し、SymPy を用意してリポジトリ直下で `python3 -P /tmp/fifth.py` を実行する。assert を有効にする。[七配置の列挙](corridor-degree-audit.md)から次数列を読み、各中央三次の位相での中心数も数える。

両側の第四座標を復元する計算は整数係数の多項式環で行う。E0, E1, H2, H3, J2, J3 の全成分を独立変数に取る。片側だけを復元したときの三次係数を零とし、両側を復元した結果の差を x の昇冪順に出す。最終列は H, E, J の三重積の番号で、添字をそれぞれ (2,3), (0,1), (2,3) の順に動かし辞書順で0から数える。さらに行条件に J2, J3 を右から、列条件に H2, H3 を左から掛けた四式を加える。行列式1なので各三重積が零である。基底変換で非零係数を固定するのは初めの評価階数2だけにより、高次係数の例外値も含む。

この証明では[三次列の局所計算](../../sections/cubic_corridor_jets.tex)のうち切捨て式だけを使い、前後の二直線列という仮定を五重接触から得た単射性で置き換える。二中心の配置では三次列の両隣の二直線への制限を分解する。

```python
from sympy import Matrix, symbols, expand, zeros, eye
from itertools import product
x,t=symbols('x t')
def mat(name,r,c):
    return Matrix(r,c,symbols(name+':'+str(r*c)))
E0,E1=[mat('E'+s+'_',2,2) for s in '01']
H0=Matrix([[1,0]])
J0=H0.T
H2,H3=[mat('H'+s+'_',1,2) for s in '23']
J2,J3=[mat('J'+s+'_',2,1) for s in '23']
H=H0+x**2*H2+x**3*H3
J=J0+t**2*J2+t**3*J3
def cf(Y,u,i):
    return Y.applyfunc(lambda f:expand(f).coeff(u,i))
def low(Y,u,n):
    return sum((cf(Y,u,i)*u**i for i in range(n)),zeros(*Y.shape))
A=H*(E0+x*E1)
D=(E1+t*E0)*J
assert cf(A,x,3)==H2*E1+H3*E0
assert cf(D,t,3)==E0*J2+E1*J3
Ax=low(A,x,3)
Dt=low(D,t,3)
Dx=x**2*Dt.subs(t,1/x)
At=t**2*Ax.subs(x,1/t)
difference=low(H*Dx,x,4)-x**3*low(At*J,t,4).subs(t,1/x)
triples=list(product([H2,H3],[E0,E1],[J2,J3]))
def vector(i):
    return eye(8).row(i)
eqs=[]
for i,j in enumerate([1,0,2,6]):
    v=(-1 if i<2 else 1)*vector(j)
    assert (cf(difference,x,i)-sum((v[k]*r*s*u for k,(r,s,u)
                                   in enumerate(triples)),zeros(1,1))).applyfunc(expand)==zeros(1,1)
    eqs.append(v)
    print(i,'-' if i<2 else '+',j)
for a,b in [(2,4),(3,5),(0,3),(4,7)]:
    eqs.append(vector(a)+vector(b))
T=Matrix.vstack(*eqs)
print('det',T.det())
assert abs(T.det())==1
from pathlib import Path
from ast import literal_eval
log=Path('research/guides/corridor-degree-audit.md').read_text()
rows=[literal_eval(s) for s in log.splitlines() if s.startswith('((')]
assert len(rows)==7
for r in rows:
    for p,d in r:
        if d!=(1,3,1):continue
        j=(p+2)%4
        print('cubic',p,'centres',sum(a==j for a,b in r),
              sum((a+len(b)+1)%4==j for a,b in r))
```

```text
0 - 1
1 - 0
2 + 2
3 + 6
det 1
cubic 2 centres 1 1
cubic 2 centres 1 1
cubic 0 centres 2 2
cubic 0 centres 2 2
cubic 2 centres 2 2
cubic 2 centres 2 2
cubic 0 centres 1 1
cubic 2 centres 1 1
```
