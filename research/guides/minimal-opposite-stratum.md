# 反対階数六の二つの型と指定辺の検算

[証明](../../sections/minimal_opposite_stratum.tex)は標数零の代数閉体で全点を扱う。
以下は [量子窓の公式](../../sections/frobenius_tensor.tex) との符号と行列の照合用である。
係数順は 01,02,03,12,13,23。定数 2 では三つの差のうち第二だけが非零、
相異なる六素数の例では三つとも非零となる。
三切断の順は 01,03,02。指定辺の第二枠を上三角行列 T で変えてから正、負の順に検査する。
非零の核があればその生成元が T の逆行列をスカラー倍したものかも検査する。

再現環境で次のコードをファイルに保存して python3 -P で実行する。
計算は有理数上で行う。一般の基底での同値性、全次数正則性、非被約な底での等式は本文による。

```python
from itertools import permutations, combinations, product
from math import prod
from sympy import Matrix, zeros, eye
v=range(4)
pairs=list(product(v,repeat=2))
def ranktest(q):
    w={}
    for p in permutations(v):
        w[p]=prod(q[a,b] if a<b else -1 for a,b in combinations(p,2))
    ranks=[]
    for k in (1,3,2):
        rest=[i for i in v if i not in (0,k)]
        order=[0,k]+rest
        def coeff(a,b):
            return w.get(tuple((a+b)[order.index(i)] for i in v),0)
        M=Matrix([[coeff(a,b) for b in pairs] for a in pairs])
        ranks.append(M.rank())
        if k==1:
            edge=[Matrix(4,4,list(c)) for c in M.columnspace()]
    T=Matrix([[1,2,0,1],[0,1,3,0],[0,0,1,4],[0,0,0,1]])
    out=[]
    for sign in (1,-1):
        def column(i,j):
            h=zeros(4);h[i,j]=1
            vec=[]
            for r in edge:
                s=r*T.T*h.T
                vec.extend((s-sign*s.T)[a,b] for a,b in pairs
                           if a<b or (a==b and sign<0))
            return Matrix(vec)
        N=Matrix.hstack(*(column(i,j) for i,j in pairs))
        assert N.shape==((36 if sign>0 else 60),16)
        out.append(N.rank())
        for c in N.nullspace():
            assert Matrix(4,4,list(c))*T==c[0]*eye(4) and c[0]!=0
    return ranks,out
for a,expected in [(1,([6,6,6],[16,15])),(-1,([6,6,6],[15,16])),
                   (2,([6,6,8],[16,16]))]:
    result=ranktest({p:a for p in combinations(v,2)})
    print(a,result)
    assert result==expected
primes=(2,3,5,7,11,13)
result=ranktest(dict(zip(combinations(v,2),primes)))
print(primes,result)
assert result==([6,6,12],[16,16])
```

```text
1 ([6, 6, 6], [16, 15])
-1 ([6, 6, 6], [15, 16])
2 ([6, 6, 8], [16, 16])
(2, 3, 5, 7, 11, 13) ([6, 6, 12], [16, 16])
```
