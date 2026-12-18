# 過剰接触と七配置の幾何的排除

[主原稿](../../sections/corridor_contact_rows.tex)。下記を /tmp/lines.py に保存し、SymPy を用意してリポジトリ直下で `python3 -P /tmp/lines.py` を実行する。assert を有効にする。[七配置の列挙](corridor-degree-audit.md)で残った三配置を読み、始点と終点の位置を検査する。

四文字の巡回語と三文字の開いた語を全て作り、零の条件と 02 から 11 への置換で値を決める。付号を保って第四座標の変更、二切断で共通の行列 K、3210 の各巡回語が与える修正項を検算する。各位置の倍率は任意であり、修正に現れる二つの行列の積が零なのでその値によらない。最後に一次系と二次系を二項一次式で掛けた写像の核次元も有理数上で確認する。

[三次曲線の排除](corridor-fifth-contact.md)と合わせた七配置の幾何的排除は、初回直線上で前点が常に一意という条件を使う。七配置への絞り込みに用いる中心数と反対鉛筆の制約は別に検証する必要がある。

```python
from itertools import product
from sympy import Matrix, symbols
def normal(word,cycle):
    a=list(word)
    sign=1
    while True:
        for i in range(len(a)-1+int(cycle)):
            j=(i+1)%len(a)
            if a[i]+a[j] in ('00','01','12','22'):return 0,None
            if a[i]+a[j]=='02':
                sign=-sign
                a[i]=a[j]='1'
                break
        else:return sign,''.join(a)
for n,c in [(4,True),(3,False)]:
    print(sorted({z for a in product('012',repeat=n) for s,z in [normal(a,c)] if s}))
def core(w):
    return -normal(w,True)[0]
u=['111','110','211','210']
print(Matrix([[core(i+w) for w in u] for i in '120']))
pairs=['10','11','20','21']
K=Matrix([[core(i+j) for j in pairs] for i in pairs])
assert K*K==Matrix.eye(4)
print(K)
single={'3210'[i:]+'3210'[:i] for i in range(4)}
for side in [lambda a:'3'+a,lambda a:a+'3']:
    A=Matrix([[int(side(a)+j in single) for j in pairs] for a in '012'])
    print(A)
    assert A*K.inv()*A.T==Matrix.zeros(3,3)
from pathlib import Path
from ast import literal_eval
log=Path('research/guides/corridor-degree-audit.md').read_text()
rows=[literal_eval(s) for s in log.splitlines() if s.startswith('((')]
assert len(rows)==7
for r in rows:
    if any(d==(1,3,1) for p,d in r):continue
    B=sorted((p+len(d)+1)%4 for p,d in r)
    assert sorted(p for p,d in r)==B==list(range(4))
    print(r)
    for p,d in r:
        if len(d)==4:
            assert ((p+3)%4,(1,1)) in r
            assert (p+3+2)%4==(p+len(d)+1)%4
for d in [1,2]:
    T=symbols('t0:2')
    C=Matrix([T[0]**(d-i)*T[1]**i for i in range(d+1)])
    D=Matrix([[int(i+j==k) for i in range(2) for j in range(len(C))]
                  for k in range(d+2)])
    print('degree',d,'kernel',2*len(C)-D.rank())
    assert 2*len(C)-D.rank()==d
```

```text
['1111']
['110', '111', '210', '211']
Matrix([[-1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0]])
Matrix([[0, 0, 0, 1], [0, -1, 0, 0], [0, 0, -1, 0], [1, 0, 0, 0]])
Matrix([[0, 0, 0, 0], [0, 0, 0, 0], [1, 0, 0, 0]])
Matrix([[0, 0, 0, 1], [0, 0, 0, 0], [0, 0, 0, 0]])
((0, (1, 1)), (1, (1, 1)), (2, (1, 1)), (3, (1, 1)))
((0, (1, 1)), (1, (1, 2, 2, 1)), (2, (1, 1)), (3, (1, 2, 2, 1)))
((0, (1, 2, 1)), (1, (1, 2, 1)), (2, (1, 2, 1)), (3, (1, 2, 1)))
degree 1 kernel 1
degree 2 kernel 2
```
