# 可換点の一般安定群と支配成分

[商の強エタール比較](../../sections/polynomial_etale_comparison.tex)と[支配部分の合流](../../sections/polynomial_dominating_sources.tex)。
四次体積で三次一形式を作ると作用に行列式の逆数が付く。微分では対角行列単位の項を引く。
標数零で各族の一つの有理点で軌道次元の下界を求める。例外型では全軌道の代表で単位成分を決定する。
他の五族の上界、非連結部分、一般性、商の指定点での分裂、通常成分の稠密性は原稿の証明による。
対角の四乗根は指数を四で割った剰余で計算する。楕円曲線の倍点式は分母を払ってから曲線式で簡約し、本文の非零条件を課す。

```sh
PYTHONPATH=computations python3 -P - <<'PY'
from verify_polynomial_poisson_dimensions import *
x,y,z,w=X
q=x*x+2*x*y+3*y*y+z*w
f=x*x+y*y+z*z+w*w
g=x*x+2*y*y+3*z*z+5*w*w
h=x*y*z+y**3+z**3+w**3
pb=sum((c*v for c,v in enumerate(pullback_tangent()[:18],1)),Matrix.zeros(4,1))
exc=sum(exceptional_tangent()[::5],Matrix.zeros(4,1))/4
reps=[log_form(list(X),(1,2,4,-7)),log_form([x,y,q],(1,3,-2)),
      rational_form(f,g,2,2),rational_form(x,h,1,3),pb,exc]
def field(v,a,b):
    return linear_change(v,a,b)-int(a==b)*v
ranks=[rank([field(v,a,b) for a in range(4) for b in range(4)]) for v in reps]
assert ranks==[12,14,15,15,12,14]
def zero(v):
    assert v.applyfunc(lambda p:p.expand())==Matrix.zeros(4,1)
zero(sum((field(exc,j,j-1) for j in range(1,4)),Matrix.zeros(4,1)))
for j in range(4):zero(field(reps[0],j,j))
zero(field(reps[1],2,2)-field(reps[1],3,3))
for j in range(3):zero(field(pb,3,j))
from itertools import product
cy=[sum(1 for a,b,c in product(range(4),repeat=3) if (a+b+c)%4==0),4,
    sum(1 for a,b in product(range(4),repeat=2) if a%2==b%2==0),1,1,1]
assert cy==[16,4,4,1,1,1]
print('orbit',ranks,'CY',cy)
from itertools import permutations
from sympy import cancel
def normal(q):
    return tuple((x-q[0])%4 for x in q)
elements={(0,*r) for r in product(range(4),repeat=3) if sum(r)%4==0}
def lengths(elements,action):
    remaining=set(elements)
    result=[]
    while remaining:
        orbit=action(next(iter(remaining)))
        assert orbit<=remaining
        remaining-=orbit
        result.append(len(orbit))
    return sorted(result)
assert lengths(elements,lambda q:{normal(p) for p in permutations(q)})==[1,3,12]
assert lengths(set(range(4)),lambda j:{j,-j%4})==[1,1,2]
a,b,u,v=symbols("a b u v")
q=Matrix([[1,1,a,1/a],[1,1,b,1/b],[1/a,1/b,1,a*b],[a,b,1/(a*b),1]])
assert all(cancel(prod(q.row(i))-1)==0 for i in range(4))
for r in range(4):
    d=(0,0,r,-r)
    assert all(sum(d[i]-j for j in d)%4==0 for i in range(4))
    assert (d[0]+d[1]-d[2]-d[3])%4==0
slope=(3*u*u+2*a*u+b)/(2*v)
double=cancel((slope**2-a-2*u-(u**2-b)**2/(4*v*v))*4*v*v)
assert cancel(double.subs(v**2,u*(u*u+a*u+b)))==0
assert cancel((u*(u*u+a*u+b)-v*v).subs({a:v*v/u**2-2*u,b:u*u}))==0
print("S4: 1+3+12, inversion: 1+1+2, row products and duplication OK")
PY
```

期待する軌道次元は 12,14,15,15,12,14、CY類数は 16,4,4,1,1,1。
四平面と二平面では局所化後にそれぞれ 1+3+12 と 1+1+2 に分かれ、大域的には各一成分。
二次鉛筆の二捩れの三元と位数四の十二元の推移性は、印付き曲線の既約表示から得る。
