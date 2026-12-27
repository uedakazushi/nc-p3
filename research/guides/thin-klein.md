# 薄い指標の局所二乗零像

[証明](../../sections/thin_klein_quartic.tex)の検算。次の Python を SymPy と Singular 4.4.1 で実行する。
Singular は有理数体に q²+1 の根を添加して四位置のアフィン環全体を計算する。
第一位置からの巡回を三回加えた二十四式である。長さ20、七乗の非消滅、八乗の消滅、
補助中心元の双楕円七次曲線型をこの順に検査する。対角変更と向きの統一後に自由な係数はなく、
両埋込みを同時に処理する。後半は三生成基底の Ore 表示で正規形が一意であることを使い、
両根で四つの中心元の全交換式と四乗の最高係数を独立に照合する。

```python
import os,subprocess
from functools import lru_cache
from sympy import I,expand
src="""ring r=(0,q),(x,y,z,a,b,c,d,e,f,g,h,j),dp;
minpoly=q2+1;
ideal I=x*b-q*y*a,y*c-q*z*b,z*a-q*x*c,
a-q*x-z*c,b-q*y-x*a,c-q*z-y*b;
map s=r,a,b,c,d,e,f,g,h,j,x,y,z;
ideal J=s(I);ideal K=s(J);I=I+J+K+s(K);
ideal G=std(I);
vdim(G);
reduce(x7,G);
reduce(x8,G);
reduce(x*b*f-(1+q)/2*(x*a*d*j+y*b*e*g+z*c*f*h),G);
quit;
"""
run=subprocess.run([os.environ.get('SINGULAR_BIN','Singular'),'-q'],
    input=src,text=True,capture_output=True,check=True)
rows=[s.strip() for s in run.stdout.splitlines() if s.strip() and not s.startswith('//')]
print(*rows,sep='\n')
assert rows==['20','(2q)*ghj','0','(q+1)*ghj']
for q in (I,-I):
    rules={'yx':[(-q,'xy')],'zy':[(-q,'yz')],'zx':[(q,'xz')]}
    for v,w in zip('xyz','zxy'):
        rules['U'+v]=[(q,v+'U'),(1,w+w)]
    @lru_cache(None)
    def normal(s):
        for j in range(len(s)-1):
            if s[j:j+2] in rules:
                out={}
                for c,w in rules[s[j:j+2]]:
                    for u,t in normal(s[:j]+w+s[j+2:]).items():
                        out[u]=expand(out.get(u,0)+c*t)
                return {u:t for u,t in out.items() if t}
        return {s:1}
    B={'xyzU':1,**{w:-(1+q)/2 for w in ('xxxz','yyyx','zzzy')}}
    for P,lam in [(B,q)]+[({v*4:1},1) for v in 'xyz']:
        for a in 'xyzU':
            out={}
            for w,c in P.items():
                for s,d in ((w+a,c),(a+w,-c*lam)):
                    for u,t in normal(s).items():
                        out[u]=expand(out.get(u,0)+d*t)
            assert not any(out.values())
    assert normal('xyzU'*4)['xxxxyyyyzzzzUUUU']==1
    print(q,'PBW OK')
```

出力

```text
20
(2q)*ghj
0
(q+1)*ghj
I PBW OK
-I PBW OK
```
