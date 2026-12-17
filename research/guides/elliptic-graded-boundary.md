# 量子境界と通常閉軌道

[主原稿](../../sections/elliptic_graded_boundary.tex)。[安定域の全軌道](elliptic-graded-forgetting.md)を二つの関数体で延長する。以下は Python 3 と SymPy で再現できる。

* 有理数体上の多項式として、積の表の結合則を正則表現で、跡対合とノルムを行列式と終結式で検査する。$Q$ と $N+2Y$ の特性多項式で判別式上の長さを再検算する。特殊値 $0,1,\infty$（最後は None）でこれらの値は本文の各台を分離する。底の重みの安定群も自明なので各指数が局所長に一致する。
* 文字を巡回順 $0,1,3,2$ で付け直し、全異文字語の三代表から巡回と平行移動で24語を作る。各係数は $p$ の整数乗。隣接交換での指数差と、可換点で交代テンソルになる対角ねじれを求める。
* $A^xB^y$ の負の第 $i$ 乗の位相指数は、文字によらない項を除けば $-ixv_i$ となる。全16選択で巡回による係数比を4を法として比較する。閉性、軌道の分離、全射性の証明は主原稿にある。

```python
import sympy as s
U,V,W,N,Q,x,z=s.symbols('U V W N Q x z')
f=N**3-U*N**2+V*N-W
delta=s.discriminant(f,N)
g=(Q**2-V)**2-4*(U+2*Q)*W
def check(h):assert s.expand(h)==0
check(s.discriminant(g,Q)-4096*W**2*delta)
X=U-N
P=V-N*X
H=X**2-4*P
J=X**2-2*P-N*X
D=P*(P-N*X+N**2)
E=H*(X-N)
I=s.eye(4)
Y=s.Matrix([[0,J,0,E],[1,0,J/2,0],[0,2,0,0],[0,0,(N-X)/2,0]])
Z=s.Matrix([[0,0,D,0],[0,J/2,0,E/2],[1,0,0,0],[0,(N-X)/2,0,-J/2]])
T=s.Matrix([[0,E,0,H*J],[0,0,E/2,0],[0,0,0,-2*H],[1,0,-J/2,0]])
B=[I,Y,Z,T]
for i in B:
    for j in B:
        C=sum(((i*j)[a,0]*B[a] for a in range(4)),s.zeros(4))
        assert (i*j-C).applyfunc(s.expand).is_zero_matrix
M=s.Matrix([[(i*j).trace() for i in B] for j in B])
check(M.det()-1024*H*D**2)
check(s.resultant(f,H,N)-delta)
check(s.resultant(f,D,N)+W**2*delta)
ch=(N*I+2*Y).charpoly(x).as_expr()
def fibers(u,v,w):
    d={U:u,V:v,W:w}
    return g.subs(d),s.resultant(f.subs(d),ch.subs(d),N)
a,b=fibers(z+2,2*z+1,z)
check(a-((Q-1)**2-4*z)*(Q+1)**2)
check(b-((x-z)**2-16*(1-z))*(x-z)**2*((x-1)**2-4*z*(z-1))**4)
print('trace and generic fibers PASS')
for t in [0,1,None]:
    h,j=fibers(1,0,0) if t==None else (a.subs(z,t),b.subs(z,t))
    print(t,s.factor(h),s.factor(j))
from itertools import permutations,product
words={}
for e,base in enumerate(((0,1,3,2),(0,1,2,3),(0,3,2,1))):
    for i,j in product(range(4),repeat=2):
        v=tuple((c+i)%4 for c in base[j:]+base[:j])
        assert words.setdefault(v,(0,1,-1)[e])==(0,1,-1)[e]
assert len(words)==24
rat={}
for v in permutations(range(4)):
    for i in range(3):
        a,b=v[i:i+2]
        t=v[:i]+(b,a)+v[i+2:]
        d=(b-a)%4
        r=words[t]-words[v]
        assert rat.setdefault(d,r)==r
print('swap',sorted(rat.items()))
print('alternating',[x for x in range(4) if all((r+x*d)%4==2 for d,r in rat.items())])
for x,y in product(range(4),repeat=2):
    for v,r in words.items():
        u=tuple((a-i*y)%4 for i,a in enumerate(v))
        q=tuple((a+i*y)%4 for i,a in enumerate(u[1:]+u[:1]))
        assert words[q]==r
        assert (x*sum(i*(a-b) for i,(a,b) in enumerate(zip(v,q)))-2*x*(1-y))%4==0
print('16 cyclic signs PASS')
```

```text
trace and generic fibers PASS
0 (Q - 1)**2*(Q + 1)**2 x**2*(x - 4)*(x - 1)**8*(x + 4)
1 (Q - 3)*(Q + 1)**3 (x - 1)**12
None Q**4 (x - 2)**4*(x - 1)**4*(x + 2)**4
swap [(1, -1), (2, 0), (3, 1)]
alternating [3]
16 cyclic signs PASS
```
