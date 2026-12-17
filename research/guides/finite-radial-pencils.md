# 同時倍率の曲線の三つの四次鉛筆

[主原稿](../../sections/finite_radial_pencils.tex)。一般の二印に対し [四積の倍率](../../sections/finite_two_mark_radial.tex) と第二の絡み合いだけを動かす。[四根の対称群](../../sections/two_mark_monodromy.tex)は既に一般の底で知られている。ここでは固定した一般の倍率直線でも群が保たれる。三方向の単純分岐と鉛筆の尽性はこの曲線についての主張である。

リポジトリ直下で次のブロックを PYTHONPATH=computations python3 -P - の標準入力に与える。Python 3、NumPy、SymPy、python-flint を用いる。行列式の入力は [既存の標本](../../computations/verify_two_mark_dominance.py)と同じで、vary には元の x を倍率 z で割って渡す。逆行列と補間の除算は有限体で行う。行列の積は二行二列と三行三列で、係数の還元前でも 41 の七乗の16倍未満であり、四乗の各畳み込みは係数を毎回還元する。判別式は整数上で計算して還元する。出力の各判別式は変数二つ、除算前と後の次数、除算後の最高係数と定数項である。

```python
import verify_two_mark_dominance as m
import numpy as np
from sympy import symbols,Poly
from flint import nmod_poly
from math import prod
p=m.p=41
mat,inv,odd,vary=m.mat,m.inv,m.odd,m.vary
def test(z):
    A, B, C, D, u, E, up = [
        np.array(r, dtype=int) % p
        for r in (
            [[2, 2], [-4, 0]],
            [[4, 3], [2, 0]],
            [[3, 1], [-1, 4]],
            [[-2, 0], [-2, -3]],
            [[0, 4], [-2, 0]],
            [[171 * pow(778, -1, p), -3], [1, 3]],
            [[-13481 * 6, 83089], [9477 * 3, 9973 * 4]],
        )
    ]
    up = up * pow(4668, -1, p) % p
    E=E*z%p
    F = inv(u) @ E @ u % p
    R, S = E @ C @ D % p, F @ A @ B % p
    Ep, Fp = R @ inv(D @ C) % p, S.T @ inv(A.T @ B.T) % p
    if z==1:
        assert [i for i in range(p) if not mat(np.eye(2,dtype=int)+i*Ep).det()]==[1,25]
    assert all(mat(x).det() for x in (A, B, C, D, u, R, S, up))
    assert mat(C @ D @ inv(D @ C) - u @ A @ B @ inv(B @ A) @ inv(u)).rank()
    assert Ep[0, 1] or Ep[1, 0] or Ep[0, 0] != Ep[1, 1]
    assert not np.any((Ep @ up - up @ Fp) % p)
    I = np.eye(2, dtype=int)
    v, vp = inv(u) @ (I - E) % p, inv(up) @ (I - Ep) % p
    g, j = u @ A % p, v @ C % p
    m, i = -inv(C) @ u @ A @ B % p, -inv(A) @ v @ C @ D % p
    h, l = (up @ A.T).T % p, vp @ D % p
    k, f = -inv(D) @ up @ A.T @ B.T % p, (-inv(A.T) @ vp @ D @ C).T % p
    V = np.zeros((4, 3, 3, 3), dtype=int)
    for r, (a, b, c) in zip(V, [(A, g, h), (C, j, k), (B, f, i), (D, l, m)]):
        r[0, 1:, 1:], r[1:, 0, 1:], r[1:, 1:, 0] = a, b, c.T
    Y=nmod_poly([0,1],p)
    data=[]
    for x in range(p):
        d=int(mat(I+(x*pow(z,-1,p)%p)*Ep).det())
        if d:data.append((x,int(mat(odd(vary(V,x*pow(z,-1,p)%p))).det())*pow(d,8,p)%p))
        if len(data)==17:break
    assert len(data)==17
    poly=sum(y*prod((Y-t)*pow(x-t,-1,p) for t,_ in data if t!=x) for x,y in data)
    return poly
t=nmod_poly([0,1],p)
rows=[test(z) for z in range(1,18)]
x,z=symbols('x z')
B=[prod((t+1-r)*pow(j-r,-1,p) for r in range(1,18) if r!=j) for j in range(1,18)]
a=[[int(sum(f[i]*g[k] for f,g in zip(rows,B))) for i in range(17)] for k in range(17)]
def convolve2d(q,r):
    b=np.zeros(tuple(2*s-1 for s in q.shape),dtype=np.int64)
    for i,j in np.ndindex(q.shape):b[i:i+r.shape[0],j:j+r.shape[1]]+=q[i,j]*r
    return b
a=np.array(a,dtype=np.int64)
c=int(a[0,0])
a=a*pow(c,-1,p)%p
def fourth(q):
    b=convolve2d(q,q)%p
    return convolve2d(b,b)%p
q=np.zeros((5,5),dtype=np.int64)
q[0,0]=1
for i,j in list(np.ndindex(5,5))[1:]:
    q[i,j]=(a[i,j]-fourth(q)[i,j])*pow(4,-1,p)%p
print(c,q)
assert np.array_equal(a,fourth(q))
import sympy as sp
f=sum(int(q[i,j])*(z-1)**i*x**j for i,j in np.ndindex(5,5))
assert c==36
a,b=1,25
def check(h,u,v,k,l):
    d=Poly(sp.discriminant(h,u),v,modulus=p)
    e=d.exquo(Poly(k,v,modulus=p))
    assert e.degree()==20 and e.gcd(e.diff()).degree()==0
    assert e.gcd(Poly(l,v,modulus=p)).degree()==0
    print(u,v,d.degree(),e.degree(),e.LC(),e.TC())
check(f,x,z,(z+a)**2*(z+b)**2,(z+a)*(z+b)*z)
check(f,z,x,(x-a)**2*(x-b)**2,(x-a)*(x-b))
for i in (a,b):
    h=[int(g.subs({x:i,z:-i}))%p for g in
       [f,f.diff(x),f.diff(z),f.diff(x,2),f.diff(z,2),sp.hessian(f,(x,z)).det()]]
    assert h[:3]==[0]*3 and all(h[3:])
    print('node',i,h)
r=sp.Symbol('r')
den=r*(x-b)-(x-a)
num=b*(x-a)-r*a*(x-b)
fo=Poly(f,z)
third=Poly(sum(fo.nth(j)*num**j*den**(4-j) for j in range(5)),x,r,modulus=p).exquo(Poly((x-a)**2*(x-b)**2,x,r,modulus=p))
assert third.degree_list()==(4,4)
check(third.as_expr(),x,r,r*r,r*(r-1))
```

```text
36 [[ 1 37  8 36 32]
 [16 14 18  7  9]
 [26  8 27 27 34]
 [17 21 40 13 40]
 [33 36 28  0 26]]
x z 24 20 2 -16
z x 24 20 15 17
node 1 [0, 0, 0, 39, 25, 33]
node 25 [0, 0, 0, 15, 31, 5]
x r 22 20 8 -8
```
