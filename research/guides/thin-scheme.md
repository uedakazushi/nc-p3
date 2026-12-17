# 長さ三の薄い指標の補間

[九方向判定](../../sections/thin_scheme_directions.tex)の検算。下の Python を SymPy と実行する。
体は有理数、階数は標数零の全拡大で同じ。平面四次式を非斉次化して関数と二偏微分を
順に直線上三型、平面を張る四型へ制限する。最後は二方向の双対数への同時制限で二乗零環を検査する。
局所長の表について、総指数4以下と各指数の半分の切り上げの和4以下の整数分割を尽くす。
四次整方程式、平坦性、局所長上界と全次数認証は本文の証明による。

```python
import sympy as s
x,y,t=s.symbols('x y t')
M=[x**i*y**(d-i) for d in range(5) for i in range(d+1)]
p=(0,0,1)
cases=[(p,(1,0,1),(2,0,1)),((t,0,2),(1,0,1)),((t,0,3),),
       (p,(1,0,1),(0,1,1)),((t,0,2),(0,1,1)),((t,t*t,3),),
       ((t,0,2),(0,t,2))]
def jet(f,Z):
    return [s.expand(g.subs({x:a,y:b})).coeff(t,i)
            for a,b,n in Z for g in (f,f.diff(x),f.diff(y)) for i in range(n)]
dims=[15-s.Matrix([jet(f,Z) for f in M]).rank() for Z in cases]
print(dims)
def partitions(n,m=8):
    if not n: yield ()
    for j in range(1,min(n,m)+1):
        for rest in partitions(n-j,j): yield (j,)+rest
h=[0,1,2,5,8,12,16,19,19]
for bound in (4,8):
    print(bound,max(sum(h[j] for j in q) for n in range(1,bound+1) for q in partitions(n) if bound==4 or sum((j+1)//2 for j in q)<=4))
```

出力

```text
[7, 7, 8, 6, 7, 8, 9]
4 8
8 19
```
