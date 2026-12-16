# 一移動の局所指標と非スカラー中山の次元上界

[主原稿](../../sections/ordinary_shift_characters.tex)では通常成分のうち
基底付き次元24以上のものを制限する。対象は標数零の代数閉体上の全AS表示である。
[定スペクトル候補](stationary-spectra.md)の全検算を先に行い、出力の remaining と照合する。
単純スペクトルと二固有値については本文の各上界を使う。位数八の二固有値は[両端の制約](eighth-two-bound.md)で足りる。
二対二符号で使うのは巡回式、交代行列の階数と対称行列の次元だけである。

## 三固有値

中山の位数 n ごとに x/b は文字の指数と関係の三つの逆指標対を表す。
d は指数の列では十六進の13である。プログラム内の整数 d は切断のために残す変数の数である。
Galois共役と文字の置換を除いた全16行を検査する。
巡回による語の指数を2nを法として決め、最小周期で係数が整合することを確認する。
先頭の d 個をそのまま残し、他の変数は整数係数の固定一次式で置き換える。
各係数は SHA-256 の出力を符号なしの整数として97で割った剰余の最小非負代表である。
乱数への依存はない。原始根を指定して有限体上で全小行列式を取り、
Singular で標準基底から商の Krull 次元を検査する。出力末尾が0なら成功である。
N=14 で切断が原点だけの行はそのまま0を返す。

射影空集合の認証なので、この検査は標数零の上界を与える。
有限体での有理点の不在を検査するものではない。
中山が動く成分や非半単純中山の除外には、正次元安定群と有限群の上界を先に使う。
AS性を小行列式だけで保証する必要はない。

## 固定点と四文字切断

後半の算術は有理数上である。原始四乗根 c に対し係数対を基底 (1,c) で掛ける。
最小変数が1または3個の全多重集合と局所跡の比を検査する。
最後の四行は c の指数、周囲次元、制限前の余法の寄与、点環の該当固有次元の上界である。
転置による損失は c の指数を a として 2−a の指標である。
局所環の最小方程式の指標公式と各不等式は本文の証明による。

```sh
python3 -P - <<'PY'
from itertools import combinations, product
from collections import Counter
from hashlib import sha256
import subprocess
p=97
assert len({pow(5,j,p) for j in range(96)})==96
def test(n,x,b):
    R=Counter(i for j in b for i in (j,-j%n))
    P={s:[(i,j) for i,j in product(range(4),repeat=2) if (x[i]+x[j])%n==s] for s in R}
    index={}; N=0
    for w in product(range(4),repeat=4):
        if w>min(w[i:]+w[:i] for i in range(4)):continue
        if sum(x[i] for i in w)%n:continue
        z=[(x[w[i-1]]+x[w[i]])%n for i in range(4)]
        if any(j not in R for j in z):continue
        if len(set(w))==1 and 2*x[w[0]]!=n:continue
        if w[:2]==w[2:] and z[0]:continue
        e=0
        for j in range(4):
            assert index.get(w,(N,e))==(N,e)
            index[w]=N,e
            e=(e+n-2*x[w[0]])%(2*n)
            w=w[1:]+w[:1]
        N+=1
    d=N-14
    if d<=0:return N,0
    names=['t'+str(i) for i in range(d)]
    def coeff(a,v):
        return int.from_bytes(sha256((str(a)+':'+v).encode()).digest(),'big')%p
    forms=names+['+'.join(str(coeff(a,v))+'*'+v for v in names) for a in range(N-d)]
    assert 96%(2*n)==0
    def entry(w):
        if w not in index:return '0'
        a,e=index[w]
        return str(pow(5,e*(96//(2*n)),p))+'*('+forms[a]+')'
    code=['ring S=97,('+','.join(names)+'),dp;','ideal I=0;']
    for s,r in R.items():
        if s*2>n:continue
        name='M'+str(s)
        code+=['matrix '+name+'[%d][%d]='%(len(P[s]),len(P[-s%n]))+
               ','.join(entry(u+v) for u in P[s] for v in P[-s%n])+';',
               'I=I,minor('+name+','+str(r+1)+');']
    code+=['option(redSB);','dim(std(I));','quit;']
    out=subprocess.check_output(['Singular','-q'],text=True,input='\n'.join(code)+'\n')
    lines=[line for line in out.splitlines() if not line.startswith('// ** ')]
    assert len(lines)==1,lines
    return N,int(lines[0])
rows={3:'0012/011 0112/011',4:'0012/012 0113/012 0122/012 1123/012',
      6:'1135/022 1335/022',8:'1135/224 1137/024 1157/022',
      12:'1159/226 1599/226',16:'1159/266 115d/226 119d/226'}
for n,block in rows.items():
    for row in block.split():
        x,b=[tuple(int(i,16) for i in seq) for seq in row.split('/')]
        N,dim=test(n,x,b)
        print(n,row,N,dim,flush=True)
        assert dim==0
from itertools import product,combinations_with_replacement
from fractions import Fraction as F
from pathlib import Path
from ast import literal_eval
import re
guide=Path('research/guides/stationary-spectra.md').read_text()
listed=set()
for row in guide.splitlines():
    if row.startswith('remaining '):
        n=int(row.split()[1])
        x,*bs=map(literal_eval,re.findall(r'\([^()]+\)',row))
        if len(set(x))==3:
            listed.update((n,x,b) for b in bs)
assert listed=={(n,*[tuple(int(i,16) for i in seq) for seq in row.split('/')])
                for n,block in rows.items() for row in block.split()}
def times(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def powj(j):
    a=(1,0)
    for _ in range(abs(j)):a=times(a,(F(1,2),F(1,2)) if j>0 else (1,-1))
    return a
assert [powj(j)[1] for j in (-3,-1,1,3)]==[-2,-1,F(1,2),F(1,4)]
# c=i, all local variable multisets of embedding dimension one or three
for h in (1,3):
    for a in combinations_with_replacement(range(4),h):
        b=[(1-u)%4 for u in a]
        if a.count(0)!=b.count(0):continue
        j=a.count(2)-a.count(3)
        assert j in (-3,-1,1,3)
for c in range(4):
    # exponents of i: rho=1/c, loss=-1/c
    N=sum(1 for w in product(range(4),repeat=4)
          if w==min(w[a:]+w[:a] for a in range(4))
          and (c*next(a for a in range(1,5) if w==w[a:]+w[:a]))%4==0)
    rank=45 if c%2 else 55
    choices=[]
    for x,y,z in product(range(21),repeat=3):
        u=20-x-y-z
        if u<0 or not 10<=x+z<=14:continue
        if c==0 and x<z or c==2 and abs(x-z)>8:continue
        n=[x,y,z,u]
        if c%2 and n[c]-n[-c]>4:continue
        choices.append(n[2-c])
    print(c,N,rank,max(choices))
    assert N-rank-16+max(choices)==6
PY
```

```text
3 0012/011 22 0
3 0112/011 22 0
4 0012/012 16 0
4 0113/012 16 0
4 0122/012 17 0
4 1123/012 17 0
6 1135/022 23 0
6 1335/022 24 0
8 1135/224 15 0
8 1137/024 14 0
8 1157/022 17 0
12 1159/226 20 0
12 1599/226 20 0
16 1159/266 15 0
16 115d/226 16 0
16 119d/226 15 0
0 70 55 7
1 60 45 7
2 66 55 11
3 60 45 7
```
