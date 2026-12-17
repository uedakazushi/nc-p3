# 接する二次曲線の交換

[証明](../../sections/tacnode_quartic_orbits.tex)の補題二つの再現。標数零。
リポジトリ直下で下の Python を実行する。SymPy の有理数体上の恒等式だけを使う。
既存の [四列の生成](../../computations/verify_quartic_tacnode.py) から
二つの定義部分を読み、D=0,1 で新たに枠を構成する。
a=0 の階数上界は小行列式の恒等的消滅による。
a=1 の簡約は多項式で元の全行を復元し、二小行列式の残りの因子は共通零点を持たない。
評価式の変形と回転も多項式恒等式であり、孤立点の重複値を除いていない。
全次数への移行と全同型の尽性は原稿を参照。

```python
from pathlib import Path
import sympy as s
src=Path('computations/verify_quartic_tacnode.py').read_text()
exec(src[:src.index('r = symbols("r"')] + src[src.index('ix = [22'):src.index('weight =')])
x,y,z,w,X,Y,Z,L=s.symbols('x y z w X Y Z L')
for D,W,M in [(0,W0,M0),(1,W1,M1)]:
    R=(M[0]*Matrix(8,8,(W*p)[:64,:])).T
    lin=R.subs({a:0,c:D*b/4})[:,[1,2,3,4,8,12]]
    assert lin.rank()<=3
    R=R.subs(a,1).subs(d,(D*b-3*D*c+D*b*b-4*b*c)/2)
    if D==0:
        P=Matrix([y*y+c*(w*w-1),y,1,w])
        assert (R*kronecker_product(P,P)).applyfunc(expand).is_zero_matrix
        continue
    A,B,C=2*b+1,2*b+S(3)/2,c-b/4-S(3)/8
    H=b*b+b+c
    assert expand(C+A*B/4-H)==0
    J=[1,2,3,5,6,11]
    for I,h in [([0,1,2,3,4,6],-(b+3)/2),([0,1,3,4,5,6],(7*b+3)/4)]:
        assert expand(R[I,J].det(method='domain-ge')-h*H**2)==0
    V,K=R.rref()
    assert list(K)==J
    V=V[:6,:]
    assert all(u.as_numer_denom()[1].is_number for u in V.applyfunc(cancel))
    assert (R-R[:,J]*V).applyfunc(cancel).is_zero_matrix
    E=V*kronecker_product(Matrix([x,y,z,w]),Matrix([X,Y,Z,L]))
    assert expand(E[4]-y*Z+z*Y)==expand(E[5]-z*L+w*Z)==0
    T=E.subs({z:1,Z:1,Y:y,L:w})
    sol=sy.solve([T[1],T[3]],x,X)
    assert expand(sol[x]-y*y-(c-S(1)/4)*(w*w-1))==0
    assert expand(sol[X]-sol[x]-(1-w)*y/2-(2*b+1)*(1-w*w)/4)==0
    g,h=T.subs(sol)[0],T.subs(sol)[2]
    assert expand(4*h-(w*w-1)*(A*w+2*y+1))==0
    assert expand(2*((b+1)*h-g)-H*w*(w*w-1))==0
    F=E.subs({z:0,Z:0})
    v=Y-L/4
    assert expand(F[1]-A*w*v+B*y*L)==0
    assert expand(F[3]-F[1]/2-y*v-C*w*L)==0
    assert expand(F[[0,2],:].jacobian([x,X]).det()-y*L+w*Y-w*L/2)==0
print('Linear parts, surface, pivot minors and both evaluation charts PASS')
for n in (0,1):
    for eta in (1,-1):
        U=[]
        for j in range(4):
            k=(n+j)%4
            V=[]
            for i in [1,-1]:
                u=-S(1-eta)/2+S(i*eta*n)/4
                e=eta*i
                Z=eta*z+u
                if n+j>=4:
                    Z=-Z-(1-e)
                    e=-e
                V.append(Matrix([Z**2+k*S(1-e)/2*Z,Z,1,e]).applyfunc(expand))
            P,N=V
            M=Matrix.hstack(P.diff(z,2)/2,P.diff(z).subs(z,0),(P+N).subs(z,0)/2,(P-N).subs(z,0)/2)
            assert N.diff(z).subs(z,0)==M[:,1]+j*M[:,0] and M.det()
            U.append(M)
        q=Q1[[(i%4**n)*4**(4-n)+i//4**n for i in range(256)],:]
        r=kronecker_product(*[m.T for m in U])*q
        T=sy.diag(-1,1,1,1)*r[ix,:]
        assert Q1*T==r
        if n==0:
            assert T==sy.eye(4)
        else:
            assert T*T==sy.eye(4)
            assert 32*T==Matrix([[-32,0,0,0],[40,32,0,0],[10,16,-32,0],[5,-4,16,32]])
            t,h=symbols('t h')
            def par(t):
                b=t-S(5)/8
                c=h+b/4+S(3)/8
                return Matrix([1,b,c,(b-3*c+b*b-4*b*c)/2])
            assert (T*par(t)+par(-t)).applyfunc(expand).is_zero_matrix
print('Both branch orders, four-position pullbacks and parameter reflection PASS')
```

出力

```text
Linear parts, surface, pivot minors and both evaluation charts PASS
Both branch orders, four-position pullbacks and parameter reflection PASS
```
