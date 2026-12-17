# 四角形の反射からの全延長

[主原稿](../../sections/reflected_quadrangle.tex)。反射が頂点を固定する場合は二文字の交換で排除できる。対辺が保たれる場合は、全256語で交換可能な対をたどり、一つでも同一文字の対が出た組を除く。残る四組の各最小語の係数を A,B,C,D とする。

Python 3 と SymPy を使い、初めに有理数体のLaurent多項式で、語の伝播と二つの切断の階数条件を調べる。核基底の支点は一項式で、出力の二行の比は主原稿の八式への単元倍。ABCD が非零である理由は頂点での評価による。続いて符号と辺番号ごとに全十六行を比較し、基底表示の六次小行列式を出力する。負符号では四対を両辺に代入する。重複値を含む全次数の証明は主原稿の二つの定理による。

```python

from itertools import product


def parts(k):
    def step(w):
        for i in range(4):
            j = (i + 1) % 4
            a, b = w[i], ((k-w[j])%4 if i==3 else w[j])
            if a == b:
                yield None
            if (a - b) % 2:
                yield (i, b, a)

    left = set(product(range(4), repeat=4))

    def closure(w):
        part = {w}
        L = [w]
        ok = True
        while L:
            z = L.pop()
            for t in step(z):
                if t is None:
                    ok = False
                    continue
                i, a, b = t
                v = list(z)
                v[i] = a
                v[(i + 1) % 4] = ((k-b)%4 if i==3 else b)
                v = tuple(v)
                if v not in part:
                    part.add(v)
                    L.append(v)
        return part, ok

    while left:
        p, ok = closure(min(left))
        left -= p
        if ok:
            yield p


assert __debug__
import sympy as s
u,v,w,x,y,z,t=s.symbols('u v w x y z t',nonzero=True)
x=y=s.S.One
coef=[[1,1,1,q] for q in [u,v,w]]+[[x,y,z,t]]
x=y=s.S.One
A,B,C,D=s.symbols("A B C D")
data={}
for a,orb in zip([A,B,C,D],parts(1)):
 q=[min(orb)]
 data[q[0]]=a
 verify=set()
 while q:
    p=q.pop()
    for i in range(4):
        j=(i+1)%4
        swap=lambda b:(1-b)%4 if i==3 else b
        b,c=p[i],swap(p[j])
        if (b-c)%2==0:continue
        r=list(p)
        r[i],r[j]=c,swap(b)
        r=tuple(r)
        m=-coef[i][b] if (b+1)%4==c else -s.S.One/coef[i][c]
        f=s.cancel(data[p]*m)
        if r not in data:
            data[r]=f
            q.append(r)
        else:verify.add(s.factor(f/data[r]))
 assert verify=={1} and len(orb)==8 and orb.issubset(data)
 print(min(orb),len(orb))
pairs=[(0,1),(2,3),(0,3),(1,2),(0,2),(1,3),(2,0),(3,1)]
M=s.Matrix([[data.get(p+q,0) for q in pairs] for p in pairs])
R=s.Matrix([[data.get(((1-q[1])%4,)+p+(q[0],),0) for q in pairs] for p in pairs])
expected=[[A*t**2*u*z+B,A+B*v**2,A+B*u*w,A*w+B*z],
          [C*u*z-D*v*w,C*u*w-D,C*t*u*v*z-D*w,C-D*t*u*w]]
for H,polys in zip([M,R],expected):
    F=H[4:,2:4]
    G=H[2:4,4:]
    K=F.T.nullspace()
    L=G.nullspace()
    assert len(K)==len(L)==2
    ratios=[s.cancel((i.T*H[4:,4:]*j)[0]/f)
            for (i,j),f in zip(product(K,L),polys)]
    assert all(not s.cancel(a).is_zero and s.cancel(a).as_coeff_Mul()[0] in [1,-1] and all(k in [u,v,w,z,t] for k in s.cancel(a).as_coeff_Mul()[1].as_powers_dict()) for a in ratios)
    print(ratios)
d=s.symbols('d',nonzero=True)
basis=list(product(range(4),repeat=2))
for e in [-1,1]:
    values={u:e,v:e,w:e,z:e,t:1,A:-1,B:1,C:d,D:d}
    for i in range(4):
        def column(a,b,p,q):
            r=[(a,b,p,q),((1-q)%4,a,b,p),(p,q,a,b),((1-b)%4,p,q,a)][i]
            return data.get(r,s.S.Zero).subs(values)*(e if i==3 and b==3 else 1)
        H=s.Matrix([[column(a,b,p,q) for p,q in basis] for a,b in basis])
        def unit(j):
            return s.eye(16)[:,4*int(j[0])+int(j[1])]
        def line(terms):
            return sum((c*unit(j) for j,c in terms.items()),s.zeros(16,1))
        f=e if i%2==0 else 1
        h=1/d if i%2==0 else d
        g=1 if i%2==0 else e
        E=s.Matrix.hstack(*(line(row) for row in [
            {'01':1,'10':-1},{'23':1,'32':-1},
            {'02':1,'31':f},{'13':1,'20':f},
            {'12':1,'21':-1,'02':h,'13':f*h},
            {'03':1,'30':-e,'02':g*h,'13':h}]))
        piv=[basis.index(j) for j in [(0,1),(2,3),(3,1),(2,0),(1,2),(0,3)]]
        J=E[piv,:].inv()*H[piv,:]
        assert (E*J-H).applyfunc(s.cancel)==s.zeros(16)
        print(e,i,s.factor(J[:,[basis.index(j) for j in pairs[:6]]].det()))
        if e==-1:
            for (a,b),m in zip([(None,0),(0,None),(-d,-1/d),(-1/d,d)],
                               [1,-1,g,-g]):
                def point(c):
                    return [0,1] if c is None else [1,c]
                P=point(a)+point(b)
                Q=point(a)+[m*x for x in point(b)]
                v0=s.Matrix([P[j]*Q[k] for j,k in basis])
                assert (E.T*v0).applyfunc(s.cancel)==s.zeros(6,1)
```

```text
(0, 1, 2, 3) 8
(0, 2, 0, 2) 8
(0, 2, 0, 3) 8
(0, 3, 1, 3) 8
[1/(t*u*z), -1/v, -1/(u*w), 1/w]
[-1/(u*v*w*z), 1/(u*w), 1/(t*u*v*w*z), -1/(t*u*w)]
-1 0 -d**4
-1 1 d**2
-1 2 -d**4
-1 3 -d**2
1 0 d**4
1 1 d**2
1 2 d**4
1 3 d**2
```
