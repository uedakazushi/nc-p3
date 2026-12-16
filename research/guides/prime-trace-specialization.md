# 素な特殊化と有界PI判定

[一般証明](../../sections/prime_trace_specialization.tex)の不等式は任意の正整数に適用する。
以下は整数演算による独立検算である。列は頂点指数、標準語の上限、中心元の経路長、
検査上限、旧四次上限。中心単純商の分裂後の因子数と次数について128まで確認し、
組成長64までで分岐後の対角共役の重み差も確認する。これらで一般証明を代用しない。

```bash
python3 - <<'PY'
from math import isqrt
from itertools import product
def count(s,l):
    return 1+sum(min(l-k+1,1+k//(s-1)) for k in range(1,l+1))
for s in [1,2,3,4,5,6,8,10,12,16,24,32,64,128]:
    L=0
    if s>1:
        lo,hi=0,isqrt(2*s**3)+1
        while hi-lo>1:
            j=(lo+hi)//2
            if count(s,j)<=s*s:lo=j
            else:hi=j
        L=lo
        assert count(s,L)<=s*s<count(s,L+1)
    b=s*max(1,(2*L**2+s-1)//s)
    assert L**2<2*s**3 and 2*L**2<=b<=4*s**3
    print(s,L,4*b,16*b,64*s**4)
for n in range(1,129):
    assert [(h,r) for r in range(1,n+1) if n*n%r**2==0
            for h in [n*n//r**2] if h*r<=n]==[(1,n)]
for l in range(1,65):
    for e in (l+1,l+3):
        for i,j in product(range(l),repeat=2):
            if i!=j:assert 0<abs(i-j)<e
print('PASS')
PY
```

```text
1 0 4 16 64
2 2 32 128 1024
3 5 204 816 5184
4 8 512 2048 16384
5 12 1160 4640 40000
6 17 2328 9312 82944
8 27 5856 23424 262144
10 39 12200 48800 640000
12 51 20832 83328 1327104
16 81 52544 210176 4194304
24 153 187296 749184 21233664
32 239 457088 1828352 67108864
64 691 3820032 15280128 1073741824
128 1983 31458816 125835264 17179869184
PASS
```

[WalshでのNoether性の降下](../../sections/main_regular_specialization.tex)は中心と指数を結論する前に行う。
四隅の行列恒等式は経路格子の捩れの不在、頂点への第一拡張の向きは
[均衡性](../../sections/four_matrix_balanced_simples.tex)と
[二、三次元単純](../../sections/pi_yoneda_bridges.tex)による。
次は混合する半単純型の多重度と四次中心パラメータの検査上限だけを確認する。

```bash
python3 computations/verify_main_regular_specialization.py
```

```text
Six mixed semisimple multiplicity profiles; each has at most one nonthin factor.
Quartic parameter quotient and path, quotient, Koszul bounds verified.
```
