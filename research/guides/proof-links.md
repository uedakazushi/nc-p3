# 四元群の二重被覆と証明の参照検査

## 特殊化の向き

[滑らかな完全交叉](../../sections/marked_gram_smoothing.tex)での正則性を
[第二補完](../../sections/klein_two_doublets.tex)の階数8の合流点に使う。
有限Frobenius条件と各内部次数の bar 複体を経て第二補完の幾何学的一般点が正則となる。
[階数10の有理点](../../sections/klein_doublet_boundary.tex)ではこの一般点から各次数の下界を得る。
素数1009での商の上界と中心性により全次数で一致する。
この有理点を[楕円曲線表示](../../sections/klein_elliptic_completion.tex)に移し、再び一般点を経て階数16の特殊点を処理する。

階数16の行列式だけなら後者の特殊点で直ちに検算できる。正則性の証明に必要な下界を、
この行列式や有限次数の計算だけから導くことはできない。一般点の正則性を開近傍全体の正則性に読み替えない。

## 四位置の係数

リポジトリのルートで実行する。第一の変換は $5r^4=6$ の正の実根で計算する。
多項式は2でEisensteinなので等式は共役な全根で成立する。
第二の変換は添字が最初の組に入る個数を $m$ とすると倍率が $c^{2m-4}$ となる。
奇数個の場合は総文字次数から係数が零で、偶数個の場合は $c^4=3/r^2$ だけを使う。
二つの変換の前後で全256成分を比較する。後半は有理数体で二点の符号と分母、階数、別の五係数における切断を検算する。

```sh
PYTHONPATH=computations python3 -P - <<'PY'
from itertools import product
from sympy import Matrix, Rational as R, simplify, diag
from verify_klein_two_doublets import gram, other_completion, cross_blocks
from verify_klein_elliptic_completion import gram_twist, coeffs
U,V,S=map(Matrix,([[1,2],[3,5]],[[2,3],[5,7]],[[2,1],[5,3]]))
T=other_completion(S,*cross_blocks(U,V))
r=R(6,5)**R(1,4)
b=[1,2*r**2/3,1/r,r/2]
a=[1,r**2/3,1/(2*r),r/5]
def normalize(B):
    return (diag(1,R(4,15))*B*diag(2,1)).applyfunc(simplify)
A,B=normalize(S),normalize(T)
X=[(r**2/3)*Z for Z in [A,B]]
z=R(28,25)
W=gram(U,V,S,T)
Y=gram_twist(*X,z,R(1))[0]
Z=gram_twist(A,B,z,R(1))[0]
for i,j,k,l in product(range(4),repeat=4):
    c=W[4*i+j,4*k+l]*a[i]*b[j]*a[k]*b[l^1]
    assert simplify(c-Y[4*i+j,4*k+l])==0
    m=sum(v<2 for v in (i,j,k,l))
    if m%2:
        assert c==0==Z[4*i+j,4*k+l]
    else:
        assert simplify(c*(3/r**2)**(m//2-1)-Z[4*i+j,4*k+l])==0
print(A,B)
for a0,a1,v,t in [(A,B,z,1),(Matrix([[1,1],[1,2]]),Matrix([[R(-13,14),R(1,13)],[-14,R(-16,11)]]),-2,-2)]:
    a,b,c,d=a0
    e,f,g,h=a1
    (f0,f1,g0,g1,e0,e1,h0,h1),(p,m,n),(q,k,o)=coeffs(a,b,c,d,R(v),R(t))
    x=a*d-f*g
    y=e*h-b*c
    assert [f0+f1*x,g0+g1*x,e0+e1*y,h0+h1*y]==[f,g,e,h]
    s=2*p*x+m
    assert 2*q*y+k==-s and s**2==m**2-4*p*n==k**2-4*q*o
    assert x*y*a0.det()*a1.det()*p*q*s*v*t*(v**2-1)!=0
    print(a0.det(),a1.det(),x,y,p,q,s)
    if t==-2:
        opp=gram_twist(a0,a1,R(v),R(t))[1]
        assert opp.det()==R(-29506135761,19712)
    else:
        assert gram_twist(a0,a1,R(v),R(t))[1].rank()==10
a,b,c,d,z,l=map(R,[5,2,3,7,-2,1])
(f0,f1,g0,g1,e0,e1,h0,h1),(p,m,n),(q,k,o)=coeffs(a,b,c,d,z,l)
x=a*d-b*c
s=2*p*x+m
y=(-s-k)/(2*q)
print(s,e0+e1*y,h0+h1*y)
assert (s,e0+e1*y,h0+h1*y)==(1,R(1,6),R(-1,4))
PY
```

```text
Matrix([[4, 1], [8/3, 4/5]]) Matrix([[123/98, 1], [8/3, 89/44]])
8/15 -1655/12936 8/15 -1655/12936 -13065/22472 -21560/2809 -269/53
1 2430/1001 40/13 27/77 -13/2 77/2 -27/2
1 1/6 -1/4
```

## 定理の後に別の補題が入る場合

[依存関係の抽出](../../scripts/classification_dependencies.py)は、見出しに参照のある証明を元の定理に戻す。
同じブロックにある証明か、参照で戻る証明があることを八起点と補助起点から確認する。
これは形式的な接続の検査である。参照を省略した論証や見出しの誤帰属までは排除しない。
数学版2437では2,207ラベルのうち9件は見出しによる接続を要する。
下の最後の検査では台帳の依存と証明本文での参照を区別する。

```sh
PYTHONPATH=scripts python3 -P - <<'PY'
from collections import Counter
import json
from classification_dependencies import ENV_RE,LABEL_RE,NAMED_PROOF,PROOF,strip_tex_comment
from replay_classification import ROOT,ROOTS,SUPPLEMENTS,trace
r,_,_=trace(ROOT,ROOTS+SUPPLEMENTS,include_statements=True)
nodes=r['nodes']
named=Counter()
direct=set()
for p in sorted({v['source'] for v in nodes.values() if v['source']}):
    t='\n'.join(strip_tex_comment(line) for line in (ROOT/p).read_text().splitlines())
    named.update(m[1] for m in NAMED_PROOF.finditer(t))
    t=NAMED_PROOF.sub('',t)
    offsets=[0]+[m.start() for m in ENV_RE.finditer(t)]+[len(t)]
    for a,b in zip(offsets,offsets[1:]):
        if PROOF.search(t[a:b]):
            direct.update(LABEL_RE.findall(t[a:b]))
keys={k for k in nodes if k.startswith(('thm:','prop:','lem:','cor:')) and nodes[k]['source']}
print(r['summary'],len(r['context']['section_refs']))
print('labelled',len(keys),'outside direct blocks',len(keys-direct))
assert not keys-direct-named.keys(),sorted(keys-direct-named.keys())
q=json.loads((ROOT/'research/validation.json').read_text())['classification_replay']['proof_attachment_review']
for k in q['first_pass']+q['continuations']:
    assert k in keys and named[k],k
    print(k,named[k])
for a,b in [('thm:klein-elliptic-completion','lem:klein-explicit-doublet-section'),
            ('thm:klein-rational-period-four','thm:klein-two-doublets-generic'),
            ('thm:klein-two-doublets-generic','thm:smooth-apolar-complete'),
            ('prop:klein-rational-full-opposite','thm:klein-elliptic-completion'),
            ('thm:algebraic-nine','lem:elliptic-derivation'),
            ('thm:finite-marked-secant-pencil','thm:finite-marked-projection-symmetry')]:
    assert b in nodes[a]['proof_refs'],(a,b,nodes[a]['proof_refs'])
assert 'thm:klein-rational-period-four' in nodes['lem:klein-explicit-doublet-section']['declared']
assert not r['summary']['cycle']
PY
```

八起点の抽出では、標識付き射影と四元群の第二補完が新たに入る。
平行な第三長方形の証明全体を直前の補題に帰属させていたため混入した
`verify_quartic_euler_derivations` と `verify_parallel_residue_border` は拡張検査で引き続き扱う。
[拡張手順](reproduction.md)に従い、新規実行時は全群をまとめて選べる。
数学版2392の照合済み出力を再利用するときは次の一群を新しいディレクトリに作り、
照合器の従来の入力列の末尾に追加する。

```sh
python3 scripts/replay_classification.py --only verify_klein_two_doublets --bind-sources --run /tmp/ncp3-two-doublets
```
