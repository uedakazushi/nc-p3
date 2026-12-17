# 二重方向の接写像

[主原稿](../../sections/fixed_double_direction.tex)。[接平面の四行列](../../sections/fixed_tangent_monodromy.tex)の (M) と三次式から [大域被覆](../../sections/seventeen_global_cover.tex) の加法型を絞る。二次初期式、三次初期式の次元、共通方向の存在を確認してから使う。三次初期式が零の場合はこの判定には含めない。

以下は Python 3 と SymPy で行う有理関数恒等式の検算。行列の成分を有理数の独立変数として開始し、最初の四行列に関しては有理関数体上で計算する。除算の単元は本文で非零としている法座標の倍率、可逆行列の行列式、分岐で非零の差と整数のみ。実現例での数値代入は用いない。下三角の表示では r,s、上三角の表示では h の添字付き変数を行列式に対応させる。

```python
import sympy as S
from itertools import product
a,b,c,d,r,s,t,u,l,m,n,k,x,y=S.symbols('a b c d r s t u l m n k x y')
v=S.Matrix([x,y])
def calc(A,G,K):
    F={}
    for i,j,h,z in product(range(2),repeat=4):
        e=A[0][i,j]*A[2][h,z]+K*A[1][i,j]*A[3][h,z]-K*A[1][j,h]*(A[3]*G.inv())[z,i]-A[2][j,h]*(G.T*A[0])[z,i]
        F[''.join(str(g+1) for g in (i,j,h,z))]=e
    T=v.dot(A[0]*v)*A[2].T*v-K*v.dot(A[1]*v)*A[3]*G.inv()*v
    return F,T
def check(p):
    assert S.cancel(p)==0,S.factor(p)
def data(rs):return [S.Matrix([[j,1],[h,0]]) for j,h in zip((a,b,c,d),rs)]
F,T=calc(data((r,s,t,u)),S.Matrix([[l,0],[n,m]]),k)
for w in F:
    if w.count('2')==2:print(w,S.factor(F[w]))
for ss in (r,-l/r):
    E={w:S.factor(e.subs({m:1/l,k:-r/s,t:r,u:s}).subs(s,ss)) for w,e in F.items()}
    sol=S.solve([E['1112'],E['1121']],(c,d),dict=True)[0]
    Q,R,P=[S.factor(E[w].subs(sol)) for w in ('1211','2111','1111')]
    if ss==r:
        check(r*Q-R+(a-b)*(r**2-l)*(l+r**2)/r)
        check(P-b*Q-(a-b)*(-a*l**2+a*l-b*l+b*r**3-b*r**2+b*r-l*n*r)/r)
        N=S.solve((P-b*Q).subs(l,r**2),n)[0]
        check(Q.subs(l,r**2).subs(n,N)-2*r**2*(a-b)*(r-1))
        check(N.subs(r,1))
    else:
        L=(l-1)*(a*l+b*r)+l*n*r
        for e,h in zip((Q,R,P),(r+1,r-l,a+b*r)):check(e+h*L/r)
        z=(a*l+b*r)*x
        for e,h in zip(T,[x*(z+l*r*y)*(z+(l+1)*r*y)/(l*r), x**2*(z+(l+1)*r*y)/l]):
            check(e.subs({m:1/l,k:-r/s,t:r,u:s}).subs(s,ss).subs(sol).subs(n,S.solve(L,n)[0])-h)
B=S.symbols('b:4')
H=S.symbols('h:4')
A=[S.Matrix([[1,i],[j,i*j+h]]) for i,j,h in zip(B,[(m*B[3]-n)/l,*B[:3]],H)]
E,T=calc(A,S.Matrix([[m,n],[0,l]]),m)
for w,e in E.items():
    if w.count('2')<=2 and S.cancel(e)!=0:print(w,S.factor(e))
for delta in (1,-1):
    sub={l:delta/m,H[0]:-m**3*d,H[1]:m**2*d,H[2]:-m*d,H[3]:d}
    Q=[S.factor(E[w].subs(sub)) for w in ('1222','2122','2212','2221','2222')]
    if delta==1:
        z=B[1]+m*B[3]
        sol={B[0]:z-m*B[2],n:(m-1)*z/m}
        for e in Q:check(e.subs(sol))
        for e,h in zip(T,[-d*m**2*y**2*(z*y+(m+1)*x),-d*m*y*(z*y+x)*(z*y+(m+1)*x)]):
            check(e.subs(sub).subs(sol)-h)
    else:
        X,Y,Z,U=B
        for e,h in zip(Q,[-m*(X-Y+m*(Z-U)),m*(X+m*Y-m*Z+m*m*U-m*n),m*m*(X-Y-m*(Z-U)),m*m*(X-m*Y+m*Z+m*m*U-m*n)]):check(e-d*h)
        check(Q[-1].subs({n:(1+m*m)*b/m,**dict.fromkeys(B,b)})-2*m**3*(m+1)*d**2)
print('rational identities pass')
for ss,cc,dd in [(-l/r,(a*l+b*r**2+b*r)/r,(-a*l**3+a*l**2*r-b*l**2*r-l**2*n*r+l*n*r**2)/r**2),(r,(a*l-b*l+b*r)/r,a*l**2-a*l*r+b*l*r+l*n*r+l*n)]:
    for w,z,j in [('1112',c,-r/l),('1121',d,r/(l*s))]:
        p=F[w].subs({m:1/l,k:-r/s,t:r,u:s})
        check(p.diff(z)-j)
        check(p.subs(s,ss).subs({c:cc,d:dd}))
for i in range(4):
    def moved(j):
        M=A[j%4]
        G=S.Matrix([[m,n],[0,l]])
        return M if j<4 else G.T*M*G
    e=S.Matrix([1,0])
    w=[1,m,1,m,1]
    G=S.Matrix([[m,n],[0,l]])
    p=w[i]*moved(i)[0,0]*moved(i+2).T*e-w[i+1]*moved(i+1)[0,0]*moved(i+3)*G.inv()*e
    for h in p:check(h)
print('normalizations pass')
g=S.Symbol('g')
B=[S.Matrix(rows) for rows in ([[1,t*b],[a,a*b]],[[1,c/t],[b,b*c]],[[1,t*d],[c,c*d]],[[1,1/a],[d,t*d/a]])]
F,T=calc(B,S.Matrix([[0,g],[g,0]]),a*g)
for w,h in [('2112',a*d-b*g),('2212',b*(a*d-c*g)),('1121',(c-a*d*g*t)/t),('1221',c*(b*t-a*d*g)/t),('1211',(b*t-a*c*g)/t)]:
    check(F[w]-(t-1)*h)
assert B[1].subs({t:-1,c:b})==B[2].subs({t:-1,c:b,d:b})
print('exchange pass')
```

```text
1122 -(k*u + l*m*r)/l
1212 -(-k*l + k*s*u + l*m*r*t - l)/l
1221 k*u + t
2112 k*s + r
2121 (k*m*s*u - k - l*m + m*r*t)/m
2211 -(k*s + l*m*t)/m
1122 h2 + h3*m
1221 -h1 - h2*m
2112 -(h0*l**2 + h3*m)/l
2211 h0 + h1*m
rational identities pass
normalizations pass
exchange pass
```
