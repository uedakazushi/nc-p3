# 合流表の通常逆像

[本文](../../sections/large_merger_fibres.tex)・[合流表](large-mergers.md)。
Python 3 と SymPy で実行。原始四乗根の両方で四位置の隣接二関係空間を
有理数体に虚数単位を添加した体で検査する。対角と単冪は有理関数の恒等式。
Jordan対の共通固有値は差を取ると消え、異なる固有値の対では作用素が可逆なので、
共通固有値がある四通りの大きさで余核の線型座標を検証すればよい。
中心化群による同一視と全表示を尽くす根拠は本文で証明する。

```python
from sympy import Matrix,eye,zeros,I,kronecker_product,diag,expand,symbols
from itertools import product
x,y,z,u=range(4)
def word(a,b):
    return eye(16)[:,4*a+b]
def rel(a,b,c):
    return word(a,b)-c*word(b,a)
for q in (I,-I):
    W=Matrix.hstack(rel(x,y,q),rel(z,x,q),rel(y,z,q)+word(x,x),
                    rel(x,u,q)+q*word(y,y),rel(y,u,q),rel(z,u,q)-q*word(x,y))
    E=diag(1,-1,-1,1)
    g=eye(4)[:,[1,0,3,2]]*diag(1,1,q,-q)
    assert W.rank()==6
    for j in (0,1):
        assert W.row_join(kronecker_product(g*E**j,g*E**(j+1))*W).rank()==6
    assert g*g==eye(4) and (g*E*g)**2==eye(4)
    t=symbols('t',nonzero=True)
    D=lambda s:diag(1,s,1/s,s**2)
    assert g*D(t)*g==t*D(1/t) and D(-t)==D(t)*E
print('PASS 2 roots, 4 adjacent pairs, inversion and shift')
# Each pair of Jordan blocks with common eigenvalue.
for a,b in product((1,2),repeat=2):
    N=lambda n:zeros(n) if n==1 else Matrix([[0,1],[0,0]])
    cols=[]
    for i,j in product(range(a),range(b)):
        X=zeros(a,b);X[i,j]=1
        C=N(a)*X-X*N(b)
        assert C[a-1,0]==0
        if a==b==2:assert C.trace()==0
        cols.append(C.reshape(a*b,1))
    assert Matrix.hstack(*cols).rank()==a*b-min(a,b)
print('PASS 4 Jordan pairs')
A,B,C,F,a,b,c,f=symbols('A B C F a b c f')
M=lambda a,b,c,f: Matrix([[1,0,0,b],[0,1,0,c],[0,a,1,f],[0,0,0,1]])
P=M(a,b,c,f)
assert (P*M(A,B,C,F)*P.inv()).applyfunc(expand)==M(A,B,C,F+a*C-A*c)
s=symbols('s',nonzero=True)
T=diag(1/s,s**-3,1,s)
assert T*M(A,B,C,F)*T.inv()==M(A*s**3,B*s**-2,C*s**-4,F/s)
print('PASS conjugacy, 4 weights')
```

```
PASS 2 roots, 4 adjacent pairs, inversion and shift
PASS 4 Jordan pairs
PASS conjugacy, 4 weights
```
