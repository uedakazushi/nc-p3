# 三次元接点の通常表示での大位数

[証明](../../sections/flag_large_orders.tex)の検算。次の Python を SymPy と実行する。
前半は有理数体とその虚数単位の添加で、直線・二次曲線の三つの基底と全ての移動固有値を調べる。
量子平面の Ore 表示で三次の正規形は一意。二頂点に寄与する重み 3,−2,−3,2 の
全列を比較する。二列ある重みでは、平方項を含まない付加列が単独で核に入るのは
移動固有値 q² のときだけである。後半は位数21と5の群の全共役類を列挙し、
対角の最高指標を引いた四倍の指数と、基準中山の指数を合わせて位数を計算する。
非対角の二類は三乗が恒等で射影位数3なので、線型位数は基準の三倍である。
各位数で原始根を逆にしても総和の二部分の位数が互いに素なので位数は変わらない。

```python
from functools import lru_cache
from sympy import I,S,expand,Matrix,zeros
for q in [S(-1),I,-I]:
    rules={'yx':[('xy',1/q)],'zx':[('xz',q)],'zy':[('yz',1/q),('xx',1/q)]}
    @lru_cache(None)
    def nf(s):
        for j in range(len(s)-1):
            if s[j:j+2] in rules:
                out={}
                for w,c in rules[s[j:j+2]]:
                    for u,t in nf(s[:j]+w+s[j+2:]).items():
                        out[u]=expand(out.get(u,0)+c*t)
                return {u:t for u,t in out.items() if t}
        return {s:1}
    def col(v,w,mu):
        out={}
        for l,rs in rules.items():
            for s,c in [(l,1)]+[(a,-b) for a,b in rs]:
                for j in range(2):
                    if s[j]!=v:continue
                    for u,t in nf(s[:j]+w+s[j+1:]).items():
                        out[l,u]=expand(out.get((l,u),0)+c*t*mu**j)
        return out
    for mu in [-1,1] if q==-1 else [-1,I,-I]:
        rows=[col(v,w,mu) for v,w in [('y','zz'),('x','yy'),('z','xy'),('z','yy'),('x','zz'),('y','xz')]]
        M=Matrix([[r.get(k,0) for r in rows] for k in sorted(set().union(*rows))])
        for a,b,m in [(0,1,1/q),(3,4,q)]:
            assert (M[:,a]==zeros(M.rows,1))==(m==mu)
            assert M[:,b+1].rank()==int(mu!=q**2)
            assert M[:,b:b+2].rank()==(1 if mu in (m,q**2) else 2)
        if mu==1/q: assert M[:,1]==(0 if q==-1 else 1)*M[:,2]
    print(q,'vertex weights OK')
from math import lcm,gcd
def check(d):
    a=2 if d==7 else 1
    G={(i,j) for i in range(d) for j in range(3 if d==7 else 1)}
    def mul(x,y):
        return (x[0]+a**x[1]*y[0])%d,(x[1]+y[1])%3
    def inv(x):
        return next(y for y in G if mul(x,y)==(0,0))
    classes={frozenset(mul(mul(h,g),inv(h)) for h in G) for g in G}
    for m in (2,4):
        orders=[]
        for C in classes:
            vals=set()
            for i,j in C:
                if j:
                    vals.add(3*m)
                    continue
                L=d*m
                weights,chi=([1,2,4,0],0) if d==7 else ([0,-1,1,3],3)
                vals.add(lcm(*(L//gcd(L,d+m*i*(4*w-chi)) for w in weights)))
            assert len(vals)==1
            orders.extend(vals)
        assert len(classes)==5
        print(d,m,sorted(orders))
check(7)
check(5)
```

出力

```text
-1 vertex weights OK
I vertex weights OK
-I vertex weights OK
7 2 [2, 6, 6, 14, 14]
7 4 [4, 12, 12, 28, 28]
5 2 [2, 10, 10, 10, 10]
5 4 [4, 20, 20, 20, 20]
```
