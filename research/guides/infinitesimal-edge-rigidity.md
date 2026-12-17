# 無限小中心からの一辺復元

[定理と証明](../../sections/infinitesimal_edge_rigidity.tex)では固定辺01から射影の値域を決める。
二中心を使う場合は第一印だけ単純であればよい。第二印では二つの射影値の外積を使う。
一つの曲線状重複点を使う場合は二次小行列式の生成イデアルの特殊ファイバーが
局所主で余長3以下なので、動く射影の二つの係数の誤差が現れる部分は長さ6以下となる。
平面束を揃えれば隣辺の共通関係が五つになり、残りも一致する。

## 平面点での課題

[外積による判定](planar-edge-rigidity.md)で以下の課題の一部が解決した。

接次元2では中心自身で単元倍による比較が未証明である。二つの射影の微分を
評価核の同じ二次元部分に取り、比の固有方向を双対数上の中心に選ぶ。
小行列式で外積を消せても、二次元の極大イデアルは単項でないため除法に注意する。
局所長18または19の場合は単純点との第一Extは一次元であり、階数2の第二印の証明は使えない。
全点が接次元2の場合は各局所長4以上で高々五点。これらは四次余剰の必要条件である。

## 検算

下を /tmp/jet.py に保存し、SymPy で python3 -P /tmp/jet.py を実行する。
有理数上で接方向を第一軸に取り、平面束の係数五つと枠の変更の符号を検査する。
続いて各長さ2から20の切断多項式環で対角イデアル、主イデアルの積の余長、
長さ3以下の局所商の双対を極大イデアル倍したときの長さを確認する。
最後の組は単純点数と接次元2の点数であり、実現の判定を含まない。

```python
from sympy import Matrix, symbols, eye, expand, diff, zeros
a,h=symbols('a h')
e=Matrix([1,0,0])
z=Matrix(symbols('z:3'))
s=symbols('s')
L=Matrix(1,3,symbols('l:3'))
A=Matrix(3,3,symbols('x:9'))
C=Matrix(3,3,symbols('y:9'))
D=Matrix.hstack(e,z,C*z).det().expand()
assert expand(D-(C[2,0]*z[0]*z[1]-C[1,0]*z[0]*z[2]+C[2,1]*z[1]**2+
                 (C[2,2]-C[1,1])*z[1]*z[2]-C[1,2]*z[2]**2))==0
def project(T,r):
    return z+h*(T*z-r*e)
res=project(A+a*eye(3)+e*L,s+(L*z)[0])-(1+h*a)*project(A,s)
assert all(x.subs(h,0)==expand(diff(x,h).subs(h,0))==0 for x in res)
print('5 coefficients, dual number lift OK')
count=0
for n in range(2,21):
    T=zeros(n)
    for i in range(1,n):
        T[i,i-1]=1
    # multiplication by t-epsilon on the free k[epsilon]/epsilon^2 module
    M=T.row_join(zeros(n)).col_join((-eye(n)).row_join(T))
    assert M.rank()==2*n-2
    for i in range(n+1):
        assert n-(T**(2*i)).rank()<=2*(n-(T**i).rank())
        for j in range(1,min(n,3)+1):
            assert (T**(1+n-j)).rank()==j-1
            assert n-(T**(i+j)).rank()<=i+j
            count+=1
print(count,'local checks OK')
cases=[]
for s in range(21):
    for f in range(6):
        if s+4*f>20 or (not f and s!=20):continue
        if s and s-1+2*f>3:continue
        cases.append((s,f))
assert cases==[(0,i) for i in range(1,6)]+[(1,1),(2,1)]
print(cases)
```

```text
5 coefficients, dual number lift OK
681 local checks OK
[(0, 1), (0, 2), (0, 3), (0, 4), (0, 5), (1, 1), (2, 1)]
```
