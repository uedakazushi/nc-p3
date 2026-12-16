# 正次元安定群と通常表示の母数

[証明](../../sections/graded_positive_modality.tex)の固定空間を有理数上で計算する。
一形式の係数80列を (微分記号, 係数単項式) の組とし、動径方向への縮約35行と
各行列による微分80行を縦に並べる。行列 (k,j,s) は変数 j とその微分を
それぞれ変数 k とその微分の s 倍に送る。指数の順序は x,y,z,u である。
零点や合同による判定を含まない。整数係数行列の階数なので標数零の任意の体で同じになる。

単独の四つは分割 4,31,22,211 の代表である。
同時不変空間では平方零の一般対の第一元を右上ブロックが単位の N とする。
第二元は本文の基底変更と一次結合により三つで尽くされる。
階数一の二元では共通像と共通核を別に調べる。
最後の行は関係の次元の和を6に固定した重み和ごとの Grassmann 多様体の次元の上限である。
各整数の全範囲を走査する。可積分性や同型による次元差は本文で別に証明する。

```sh
python3 -P - <<'PY'
from itertools import product
from sympy import Matrix, zeros

def mon(d):
    return [w for w in product(range(d+1),repeat=4) if sum(w)==d]
def add(a,i,j=None):
    return tuple(u+int(i==t)-int(j==t) for t,u in enumerate(a))
P=[(i,a) for i in range(4) for a in mon(3)]
C=Matrix([[int(b==add(a,i)) for i,a in P] for b in mon(4)])
assert C.shape==(35,80) and C.rank()==35

def act(pairs):
    D=zeros(80)
    for m,(i,a) in enumerate(P):
        for k,j,s in pairs:
            if i==j:
                D[P.index((k,a)),m]+=s
            if a[j]:
                D[P.index((i,add(a,k,j))),m]+=s*a[j]
    return D
def dim(*ops):
    M=C
    for op in ops:
        M=M.col_join(act(op))
    return 80-M.rank()

J=[(i,i+1,1) for i in range(3)]
N=[(0,2,1),(1,3,1)]
single=[dim(a) for a in [J,J[:2],N,J[:1]]]
pairs=[dim(N,q) for q in [N[:1],[(0,3,1)],[(0,1,1),(2,3,-1)]]]
small=[dim([(0,3,1)],[(0,2,1)]),dim([(0,3,1)],[(1,3,1)])]
assert single==[7,11,15,21] and pairs==[9,9,3] and small==[9,15]
print(single,pairs,small)

def bound(n):
    return max(sum(i*(j-i) for i,j in zip(l,n))
               for l in product(*(range(j+1) for j in n)) if sum(l)==6)
print([bound(a) for a in [(4,4,4,2,1,1),(4,4,5,2,1),(1,4,6,4,1),
                         (4,2,2,2,2,1,1,1,1),(3,2,2,2,2,2,1,1,1)]])
PY
```

出力は次の通り。

```text
[7, 11, 15, 21] [9, 9, 3] [9, 15]
[12, 14, 16, 8, 7]
```

この計算に as4 は不要である。通常関係全体の次元と最大次元成分の個数を使う箇所は
[固定入力](graded-source-totals.md)に従う。
