# 通常成分ごとの有限性

[証明](../../sections/graded_special_fibres.tex)で用いる[支配成分表](../../sections/graded_dominant_components.tex)
を整数計算で集計する。成分族を一行ずつ直接入力し、最後の列で複号を数える。
中山の位数の上限を指定した閉集合ではなく、指定した冪が恒等である閉集合を使う。
次元が同じ場合には閉包含が一致になる。位数を課した後の成分数だけを比較することはできない。

ここでの十九対十二は添字成分を支配する通常成分に限る。固定as4の全成分表の仮定を追加すれば
[通常源の集計](../../sections/graded_source_totals.tex)の有限群の二行は159と48であり、
全特殊ファイバー有限が207、うち非支配が188となる。その仮定は下の集計には使わない。

~~~python
from math import lcm,gcd
h=4*lcm(*range(1,8))
assert h==1680
# name, N, d, N_h, d_h, signed multiplicity
rows=[
('L1111',1,18,(h**3+6*h*h+3*h*gcd(h,2)+8*h+6*gcd(h,4))//24,15,1),
('L112',1,18,h//2+1,17,1),
('R22',2,17,1+int(h%2==0),17,1),
('R13',1,22,1,22,1),
('S23',1,21,1,18,1),
('E3',1,15,1,14,1),
('M',1,16,(h*h//2 if h%2==0 else 0),14,1),
('split',1,15,2*h,14,1),
('I',3,15,h*(1+2*int(h%3==0)),14,2),
('op',8,15,8*int(h%4==0),15,2)]
assert all(d>e or (d==e and m==n) for _,n,d,m,e,k in rows)
finite={a:n*k for a,n,d,m,e,k in rows if d==e}
assert finite==dict(R22=2,R13=1,op=16)
total=sum(n*k for _,n,d,m,e,k in rows)
assert total==31 and total-sum(finite.values())==12
print(h,finite,184*384)
~~~

出力

~~~text
1680 {'R22': 2, 'R13': 1, 'op': 16} 70656
~~~

## 四固定点の釣り合い型における枠の滑らかさ

[三接点の階数十七開](../../sections/terminal_image_reductions.tex)での局所次元の根拠を検査する。
[固定出典](../BASELINE.md)の四固定点の向きの検算と同一の外部JSONを使う。
有理点は (2,4,3,5)、入力は元の最高256係数と偶奇二枠を繰り返した四枠、
体の生成元は sqrt(39889)、剰余値64、素数97である。
下を frame.py に保存し、リポジトリ直下で
`PYTHONPATH=computations python3 -P frame.py 入力.json` とする。
係数表は転載しない。指定入力についての検算で、固定出典での全次数判定や
その有理点と外部入力の同定は別の前提である。826群の内部計算には数えない。

~~~python
import json,sys
from itertools import product
import sympy as s
from flint import nmod_mat as Mat
from verify_external_four_fixed_orientation import certificate
data=json.load(open(sys.argv[1]))
certificate(data)
assert data['prime']==97 and data['root_residues']=={'sqrt(39889)':64} and len(data['slot_bases'])==4
p=97
res={s.sympify(k):s.Integer(v) for k,v in data['root_residues'].items()}
def reduce(v):
    a,b=s.cancel(s.sympify(v).subs(res)).as_numer_denom()
    assert a.is_Integer and b.is_Integer
    return int(a)*pow(int(b),-1,p)%p
words=list(product(range(4),repeat=4))
w=dict(zip(words,map(reduce,data['tensor'])))
for i,b in enumerate(data['slot_bases']):
    w={q:sum(reduce(b[q[i]][j])*w[q[:i]+(j,)+q[i+1:]] for j in range(4))%p for q in words}
def rev(q):a,b,c,d=q;return c,b,a,d
cuts=[Mat(16,16,[w[f(q)] for q in words],p) for f in (lambda q:q,rev)]
columns=[]
for m in cuts:
    assert m==m.transpose() and m.rank()==6
    for k in range(4):
        idx=[4*i+k for i in range(4) if i!=k]+[4*k+j for j in range(4) if j!=k]
        assert Mat([[int(m[j,t]) for t in idx] for j in range(16)],p).rank()==6
    u,n=m.nullspace()
    assert n==10
    inverted=len(columns)>0
    for j,k in product(range(n),repeat=2):
        columns.append([int(u[4*a+b,j]*u[4*c+d,k]) for a,b,c,d in (map(rev,words) if inverted else words)])
for sign in (1,-1):
    pairs=[(a,b) for a,b in product(range(16),repeat=2) if a<b or a==b and sign==1]
    test=Mat([[row[16*a+b]+sign*row[16*b+a] for a,b in pairs] for row in columns],p)
    assert len(pairs)-test.rank()==38
print('PASS: eight Jacobian ranks 6, eigenspaces 38 + 38')
~~~
PASS: eight Jacobian ranks 6, eigenspaces 38 + 38
