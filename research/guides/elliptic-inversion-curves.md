# 反転型三曲線と合流

[主原稿](../../sections/elliptic_inversion_curves.tex)。[二通常曲面の導手](elliptic-graded-conductor.md)を使う。次は Python 3 と SymPy によるガウス有理数体上の一変数多項式計算である。

* 最初の四例は反転に時計行列と巡回移動を合成したもの。最後の (2,2) は比較用に別に取った正符号曲面上の族を表す。四コピーのうち最後の0、1、2コピーに二位置の交換を施し、各列に交代記号を適用する。三語を全て走らせ、残り一語は各列の欠けた文字を取る。ねじれ後の文字の一斉移動を仮定しない。
* 巡回符号と外積作用の特性多項式も恒等式で調べる。無限遠は次数2のテンソルの斉次化で含まれる。縮約の各項は次数8に斉次化する。
* フーリエ変換は256語の各々について64語を全て足す。一次方向がどの文字を二回使うかが、接触の判定に必要となる。安定群の倍率と局所環の貼合せの証明は主原稿にある。

```python
import sympy as s
from itertools import combinations
h,d,e,r,p,q=s.symbols('h d e r p q')
I=s.I
words={}
for c,v in zip((h,d,e,r,p,q),((0,0,0,2),(0,0,1,1),(0,1,0,1),(0,1,3,2),(0,1,2,3),(0,3,2,1))):
 for i in range(4):
    for j in range(4):
        w=tuple((b+i)%4 for b in (v[j:]+v[:j]))
        assert words.setdefault(w,c)==c
pairs=list(combinations(range(4),2))
def perm(v):
 return (-1)**sum(a>b for i,a in enumerate(v) for b in v[i+1:])
s0=s.symbols('s')
from itertools import product
def twisted(x,y):
 C=s.zeros(6)
 z={}
 for w,a in words.items():
    t=tuple((y-j)%4 if i%2 else j for i,j in enumerate(w))
    a={p:1,q:1,r:1,d:s0**2,e:s0**2,h:s0}[a]*I**(x*(t[1]+t[3])%4)
    z[t]=a
    u,v=t[:2],t[2:]
    if u[0]==u[1] or v[0]==v[1]:continue
    b=tuple(i for i in range(4) if i not in v)
    C[pairs.index(tuple(sorted(u))),pairs.index(b)]+=perm(u)*perm(v+b)*a
 return z,C
from itertools import permutations,combinations_with_replacement
from collections import Counter
P=[(0,1,2,3),(0,2,1,3),(0,1,3,2)]
M=(1-s0**2)**2
N=(1+s0**2)**2
def test(a):assert s.expand(a)==0
for x,y in [(0,0),(1,0),(0,1),(1,1),(2,2)]:
 if x==2:
    z={w:{p:s0**2,q:s0**2,r:1,d:s0**2,e:1,h:s0}[a] for w,a in words.items()}
 else:
    z,C=twisted(x,y)
    for w,a in z.items():test(z[w[1:]+w[:1]]-(-1)**(x*(1-y))*a)
    t=s.Symbol('t')
    test(C.charpoly(t).as_expr()-t**4*(t**2-16*y*(M if x==0 else -N)))
 ww=[{tuple(w[i] for i in a):val for w,val in z.items()} for a in P]
 out=[]
 for ks in combinations_with_replacement(range(3),4):
    if ks[0]!=0 or 2 in ks or sum(ks)>2:continue

    co=Counter()
    for a in ww[0]:
        for b in ww[ks[1]]:
            if any(i==j for i,j in zip(a,b)):continue
            for c in ww[ks[2]]:
                if any(i in (j,k) for i,j,k in zip(c,a,b)):continue
                f=tuple(6-i-j-k for i,j,k in zip(a,b,c))
                if f not in ww[ks[3]]:continue
                co[tuple(sorted((ww[t][w] for t,w in zip(ks,[a,b,c,f])),key=str))]+=s.prod(perm(v) for v in zip(a,b,c,f))
    val=s.factor(sum(m*s.prod(cc) for cc,m in co.items()))
    out.append(val)

 a,b,c=out
 test(a-192*(2*(M*M+N*N)-M*N))
 if x==2:
    test(b-192*N*(2*N-M))
 elif y==0:
    test(c-64*(2*(M*M+N*N)-3*M*N))
 else:
    test(c-64*(2*(M*M+N*N)+M*N))
    test(b-192*(N if x==0 else M)**2)
 print(x,y,'PASS')

for v in product(range(4),repeat=4):
 z=[0,0,0]
 for w,coef in words.items():
    z[{d:2,e:2,p:0,q:0,r:0,h:1}[coef]]+=I**(-sum(i*j for i,j in zip(v,w))%4)

 expected=[0]*3
 for j in range(4):
    a=(-1)**j
    if v==(j,)*4:expected=[a*n for n in [24,16,24]]
    if sorted(v)==sorted([j,j,(j+1)%4,(j-1)%4]):expected=[a*n for n in [-8,0,8]]
    if sorted(v)==sorted([j,j,(j+2)%4,(j+2)%4]):expected=[a*n for n in [-8,16,-8]]
 assert z==expected
print('Fourier PASS')
```

```text
0 0 PASS
1 0 PASS
0 1 PASS
1 1 PASS
2 2 PASS
Fourier PASS
```
