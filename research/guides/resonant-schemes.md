# 共鳴の引戻しと全軌道の射影の検算

[四形式枝と引戻し](../../sections/resonant_formal_intersections.tex)と
[特殊化の射影](../../sections/orbit_weighted_projection.tex)の二つの計算を独立に行う。
以下はリポジトリのルートで、Python の assert を有効にして実行する。

## 四形式枝の入力

```sh
python3 computations/verify_quantum_resonant_cone.py
```

係数体は $\mathbb Q[a]/(a^4+1)$。二切断のSchur補の二次項を全91単項式で調べ、
200行、一次階数187、軌道階数56、横断13方向、障害11式を確認する。
四つの族の存在と接錐の包含は[全通過成分の証明](../../sections/quantum_all_incident.tex)による。
初項から形式グラフを戻すには、係数行列が余次元1で単射であることを使う。
二次式の一致だけから高次項を無視する方法は使っていない。

## 有理係数でのイデアル演算

下の SINGULAR 入力を使う。$p_0^2+p_1p_2$ を跡零行列の二次形式とし、
コードの b と t は本文の混合内積の2倍である。
出力は順に四枝の次元 5,7,7,9 と引戻し六行の次元 3,6,6,3,5,2、
最後に PASS が出る。終了コードに加え、全出力に `?` の診断がないことを検査する。
共有ライブラリ p_Procs_FieldQ.so を利用できないときの低速動作の通知は別である。
準素性は完全交叉と一般点での計算、正則列からの自由拡大は本文の論証を使う。被約化する前の二切断スキーム自体には
四枝の共通部分のイデアルを代入しない。

```sh
Singular -q <<'SING'
ring S=0,(p0,p1,p2,q0,q1,q2,h,f0,f1,f2,x,y,z),dp;
ideal P=p0,p1,p2;
ideal Q=q0,q1,q2;
ideal F=f0,f1,f2;
ideal G=x,y,z;
ideal M=p0*q1-p1*q0,p0*q2-p2*q0,p1*q2-p2*q1;
ideal L=F+G+M;
ideal B=Q+G;
ideal D=F+ideal(h)+M;
ideal C=Q+ideal(h);
ideal O=intersect(B,D);
proc equal(ideal I,ideal J)
{
  if(size(reduce(I,std(J)))+size(reduce(J,std(I)))!=0){ERROR("different ideals");}
}
proc checkDim(ideal I,int n,poly a)
{
  ideal J=std(I);
  print(dim(J));if(dim(J)!=n){ERROR("dimension");}
  if(a!=0 && (reduce(a,J)==0 || reduce(a^2,J)!=0)){ERROR("square zero");}
}
equal(O,M+Q*F+h*Q+G*F+h*G);
equal(L+O,F+G+M+h*Q);
equal(L+O,intersect(F+G+Q,L+ideal(h)));
equal(O+C,C+F*G);
equal(O+C,intersect(C+G,C+F));
equal(L+C,L+C+O);
equal(intersect(intersect(L,O),C),M+h*G+Q*F);
poly u=p0^2+p1*p2;
poly v=q0^2+q1*q2;
poly b=2*p0*q0+p1*q2+p2*q1;
poly t=2*p0*f0+p1*f2+p2*f1;
poly w=f0^2+f1*f2;
ideal T=u,v,h^2;
checkDim(L,5,0);
checkDim(B,7,0);
checkDim(D,7,0);
checkDim(C,9,0);
checkDim(L+T+ideal(h*b),3,h);
checkDim(O+T,6,h);
checkDim(C+ideal(u,t*y,t^2*x*z,w*y^2,w*x*z),6,t*x*z);
checkDim(L+O+T,3,h);
checkDim(O+C+ideal(u),5,0);
checkDim(L+C+ideal(u),2,0);
equal(O+C+ideal(u),intersect(C+G+ideal(u),C+F+ideal(u)));
ideal A0=C+ideal(u,t,w);
ideal A1=C+ideal(u,y,w,t^2);
ideal A2=C+ideal(u,x,y);
ideal A3=C+ideal(u,x,y^2,t);
ideal A4=C+ideal(u,z,y);
ideal A5=C+ideal(u,z,y^2,t);
ideal NC=C+ideal(u,t*y,t^2*x*z,w*y^2,w*x*z);
equal(NC,intersect(intersect(A0,A1),intersect(intersect(A2,A3),intersect(A4,A5))));
poly e=x*z*(p0*f1-p1*f0);
if(reduce(e^3,std(NC))==0 || reduce(e^4,std(NC))!=0){ERROR("exponent");}
ideal R0=M+ideal(u,v,b);
equal(O+T+ideal(h,b),intersect(F+R0+ideal(h),Q+G+ideal(u,h)));
print("PASS: ideals, dimensions and four square-zero tests, primary intersection and exponent witness");
exit;
SING
```

## 十二次行列式の二つの重複度

Pieri則の箱の追加を全て数える。零成分を補い、負の最終成分も含める。各段の
自明・随伴重複度は 1,3 と 0,3 である。差を取ると 1,0 になる。

```sh
python3 - <<'PY'
from itertools import combinations_with_replacement
def add(p):
    return {tuple(t+(j==i) for j,t in enumerate(p)) for i in range(4) if i==0 or p[i-1]>p[i]}
for n in [6,5]:
    inv=adj=0
    for a in combinations_with_replacement(range(5),3):
        if sum(a)!=n:continue
        p=a[::-1]+(0,)
        q=tuple(4-x for x in a)+(0,)
        t=tuple(3-x for x in q[::-1])
        m=int(p==t)
        r=len(add(p)&add(t))-m
        print(n,p,t,m,r)
        inv+=m
        adj+=r
    print(inv,adj)
    assert (inv,adj)==((1,3) if n==6 else (0,3))
PY
```

別に、対称群の全共役類で内積を取る。Frobenius の指標公式で、
冪和の積にVandermonde行列式を掛けて階段を加えた単項式の係数を読む。
各サイクル型の中心化群の位数で割り、全てを有理数で足す。
二列、三組の分割は (6,6) と (4,4,4)、第一枠は自明型 (3,3,3,3) と
随伴型 (4,3,3,2) である。Schur–Weyl 双対性により得られるのは同じ重複度である。

```sh
python3 - <<'PY'
from itertools import product
def parts(n,a=12):
    if n==0:yield ();return
    for i in range(1,min(n,a)+1):
        for t in parts(n-i,i):yield (i,)+t
def chi(l,c):
    from itertools import permutations
    m=len(l)
    wt={(0,)*m:1}
    for j in c:
        t={}
        for x,v in wt.items():
            for i in range(m):
                if x[i]+j>l[i]+m-1-i:continue
                y=list(x)
                y[i]+=j
                t[tuple(y)]=t.get(tuple(y),0)+v
        wt=t
    return sum((-1)**sum(p[i]>p[j] for i in range(m) for j in range(i+1,m))*wt.get(tuple(l[i]-i+p[i] for i in range(m)),0) for p in permutations(range(m)))
from math import factorial,prod
from collections import Counter
from fractions import Fraction
for l,expected in [((3,3,3,3),1),((4,3,3,2),0)]:
 coefficient=sum(Fraction(chi(l,c)*chi((6,6),c)*chi((4,4,4),c),prod(i**j*factorial(j) for i,j in Counter(c).items())) for c in parts(12))
 print(l,coefficient)
 assert coefficient==expected
PY
```

どちらも重複度の検算であり、共通の整数評価点を列挙したものではない。
整数点には本文の停止探索を使える。重み2の出力一つを計算するための線型結合は別途必要である。
