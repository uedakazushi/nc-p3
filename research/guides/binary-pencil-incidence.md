# 二元商の印の閉埋込みと全有理入力の判定

[主原稿](../../sections/binary_pencil_incidence.tex)。有限辺の二元商の印を検出するには三平面 H の四つの標準チャートで、交代差の十一行小行列式を調べる。階数が十なら核の二本を射影直線の座標にして、四行三列の最大余因子から三次式の基底を得る。全入力の判定では、[剰余体のソクル検査](residue-field-certificate.md)と組み合わせる。正次元辺の存在と両対称化はそれぞれ該当する枝で有理数上に残す。全ての素数で失敗することを逐次探索する必要はなく、否定の判定には [従来の全入力計算](../../computations/finite_rank_recognition.py) が使える。

以下を /tmp/pencil.py に保存し、リポジトリ直下で `PYTHONPATH=computations python3 -P /tmp/pencil.py` を実行する。SymPy と python-flint を使う。一方向と両方向の二標本について、有理係数で交代積 F、交代差 P、三平面の三方向の微分 D、辺の制限の全微分 E の順に階数を調べる。微分は P の核から余核に移す。E の階数から D の階数を引くと十三を得る。任意の辺については本文の二つの印と接方向を除く証明を用いる。

```python
from itertools import combinations
import sympy as s
from verify_finite_rank_recognition import binary_sample

for both in [False,True]:
    T=binary_sample(both)
    piv=T.rref()[1]
    M=T[:,piv].T
    M=M[:,M.rref()[1]].inv()*M
    assert M[:,:12]==s.Matrix.hstack(*[s.eye(6)[:,i:i+4] for i in range(3)])
    L=M[:,12:]
    def mult(j):return s.eye(9)[:,j:j+6]
    F=s.Matrix.hstack(*[mult(i)*L[:,j]-mult(j)*L[:,i]
                         for i,j in combinations(range(4),2)])
    def phi(B):
        rows=[]
        for i,j in combinations(range(3),2):
            rows.append(s.Matrix.hstack(*[
                B[i] if k==j else -B[j] if k==i else s.zeros(6,4)
                for k in range(3)]))
        return s.Matrix.vstack(*rows)
    P=phi([M[:,4*i:4*i+4] for i in range(3)])
    C=s.Matrix.hstack(*P.T.nullspace()).T
    N=s.Matrix.hstack(*P.nullspace())
    def proj(B):return (C*phi(B)*N).reshape(16,1)
    D=s.Matrix.hstack(*[proj([L if i==k else s.zeros(6,4)
                             for i in range(3)]) for k in range(3)])
    E=s.Matrix.hstack(*[proj([s.eye(6)[:,a]*s.eye(4)[b,:] if i==k
                              else s.zeros(6,4) for i in range(3)])
                        for k in range(3) for a in range(6) for b in range(4)])
    ranks=tuple(A.rank() for A in [F,P,D,E])
    assert ranks==(5,10,3,16)
    print(both,ranks)
```

```text
False (5, 10, 3, 16)
True (5, 10, 3, 16)
```
