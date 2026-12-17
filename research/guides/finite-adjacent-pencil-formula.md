# 隣接二辺の行列式と旗の八点

[主原稿](../../sections/finite_adjacent_pencil_formula.tex)。四乗根の次数は[旗と極](../../sections/finite_two_mark_flags.tex)と[特殊化](../../sections/finite_two_mark_moving_flag.tex)、原点での位数は[四つの平面](finite-three-edges-update.md)から従う。最高次係数は原稿で直接消去する。残る二係数を確認する下記コードを一時ファイルに保存して、Python 3、SymPy、python-flint の環境で `python3 ファイル名` として実行する。assert を有効にする。三つのプロセスを使う。

各旗の斉次座標を張る八個のテンソルの独立性だけに有理数への特殊化を使う。跡と二乗の跡は全64組とも有理関数体 Q(t,x,d) 上で、d は行列式比。gauss は消去した主元を逆順に使い (M0+P) U = Q を全列で解く。分数の分子と分母は整数係数の多変数多項式で、零には None を使う。Q は第二、第三式、P は第三、第四式の差である。特殊値は行列式の恒等式を正則に延ばすことで扱い、計算で割った式の非消滅は最終仮定に加えない。

```python
from sympy import *
from flint import fmpz_mpoly_ctx
from itertools import product
def pair(a,h,t,n,d):
    b=(d-1)*(a-d*h)+t*(h+1)
    A=Matrix([[a,1],[b,h]])
    P=Matrix([[(a*n+a+d**2-d*h*n-n*t-t)/d,n],[((d-1)*(a*(n+1)-d*h*n)+t*(n+1))/d,1]])
    B=(A.inv()*P).applyfunc(cancel)
    F=Matrix([[1,1],[0,d]])
    Y=Matrix([[d,0],[t,1]])
    assert all(cancel(v)==0 for v in F*P-Y*B*A)
    return A,B
def parts(a,h,t,n,c,f,x,y,d):
    A,B=pair(a,h,t,n,d)
    C,D=pair(c,f,x,y,d)
    u=Matrix([[0,-1],[0,1-d]])
    v=u/(1-d)
    r=Matrix([1-d,-x])*Matrix([[1-d,-t]])
    s=diag(1/(1-d),0)
    g=u*A;j=v*C;m=-C.inv()*g*B;i=-A.inv()*j*D
    H=B.inv()*r.T;l=(B*A).T*s*D;k=-D.inv()*r;ff=-C.T*l.T*A.inv()
    u1=Matrix([[1-d,1],[0,0]])
    return [A,B,C,D,g,H,i,j,k,l,ff,m,B.inv()*diag(0,1),-D.inv()*diag(0,1),u1*A,-C.inv()*u1*A*B]
def odd(data):
    A,B,C,D,g,h,i,j,k,l,f,m,ph,pk,qg,qm=data
    def column(n):
        X,Y,Z,T=[[zeros(2),zeros(2)] for _ in range(4)]
        (X,Y,Z,T)[n//8][n//4%2][n//2%2,n%2]=1
        rows=[]
        for a,b,c in product(range(2),repeat=3):
            rows.extend([(A*Z[b]-Z[b]*A)[a,c]+(j*T[c])[a,b]-(l*Y[a])[c,b],
             (C*T[c]-T[c]*C)[a,b]+(g*Z[b])[a,c]-(f*X[a])[b,c],
             (X[a]*B-B*X[a])[b,c]+(Y[b]*m)[a,c]-(T[c]*k)[a,b],
             (Y[b]*D-D*Y[b])[a,c]+(X[a]*i)[b,c]-(Z[c]*h)[b,a],
             -(T[c]*pk)[a,b],-(Z[c]*ph)[b,a],(qg*Z[b])[a,c],(Y[b]*qm)[a,c]])
        return Matrix(rows)
    R=Matrix.hstack(*(column(n) for n in range(32)))
    M=zeros(32);P=zeros(32);Q=zeros(32)
    for i in range(8):
        M[4*i:4*i+4,:]=R[8*i:8*i+4,:]
        P[4*i+2:4*i+4,:]=R[8*i+4:8*i+6,:]
        Q[4*i+1:4*i+3,:]=R[8*i+6:8*i+8,:]
    return M,P,Q
ns='a h t n c f x y d'.split()
ctx=fmpz_mpoly_ctx.get(tuple(ns))
sym=symbols(' '.join(ns))
one=ctx.constant(1)
def poly(v):return ctx.from_dict({k:int(z) for k,z in Poly(v,*sym,domain='ZZ').terms()})
def rat(v):
    n,d=cancel(v).as_numer_denom()
    return poly(n),poly(d)
def red(n,d):
    if not n:return None
    assert d
    g=n.gcd(d)
    return n/g,d/g
def mul(a,b):
    if not a or not b:return None
    return red(a[0]*b[0],a[1]*b[1])
def add(a,b):
    if not a:return b
    if not b:return a
    return red(a[0]*b[1]+b[0]*a[1],a[1]*b[1])
def gauss(M,Q):
    entries={ij:rat(M[ij]) for ij in product(range(32),repeat=2) if M[ij]}
    rhs={ij:rat(Q[ij]) for ij in product(range(32),repeat=2) if Q[ij]}
    hist=[]
    for z in range(32):
        rows=[sum(k==i for k,l in entries) for i in range(32)]
        cols=[sum(l==j for k,l in entries) for j in range(32)]
        def cost(ij):
            i,j=ij;n,d=entries[ij]
            return (rows[i]-1)*(cols[j]-1)*(len(n)+len(d))**2,len(n)+len(d),i,j
        i,j=min(entries,key=cost)
        n,d=entries[i,j]
        vs={l:mul(entries[i,l],(-d,n)) for l in range(32) if (i,l) in entries and l!=j}
        bs={l:mul(rhs[i,l],(d,n)) for l in range(32) if (i,l) in rhs}
        hist.append((j,vs,bs))
        for k in range(32):
            if k==i or (k,j) not in entries:continue
            for r,r0,sg in [(entries,vs,1),(rhs,bs,-1)]:
                x,y=entries[k,j]
                for l,v in r0.items():
                    vv=add(r.get((k,l)),mul((sg*x,y),v))
                    if vv:r[k,l]=vv
                    else:r.pop((k,l),None)
        entries={ij:u for ij,u in entries.items() if ij[0]!=i and ij[1]!=j}
    sol={}
    for j,vs,bs in reversed(hist):
        for k in range(32):
            val=bs.get(k)
            for l,v in vs.items():val=add(val,mul(v,sol.get((l,k))))
            if val:sol[j,k]=val
    return sol

pts=[(0,0,0),(0,0,1),(0,1,0),(1,0,0),(-1,0,0),(0,1,-1),(0,2,0),(1,0,1)]
def basis():
    for z in [1,5]:
        rows=[]
        for a,h,n in pts:
            A,B=pair(*map(Integer,[a,h,z,n,5]))
            assert A.det() and B.det()
            rows.append([x*y for x in A for y in B])
        assert Matrix(rows).rank()==8

def test(k):
    t,x,d=sym[2],sym[6],sym[8]
    a,h,n=pts[k//8];c,f,y=pts[k%8]
    data=[m.applyfunc(cancel) for m in parts(a,h,t,n,c,f,x,y,d)]
    A,B,C,D=data[:4]
    assert all(cancel(m.det())!=0 for m in data[:4])
    w=Matrix([d-1,x])
    s=(d-1)**2-t
    r1=-d**2*s*C[1,0]/(f+1)
    r2=-s*Matrix.hstack(w,D*w).det()/(((d-1)**2-x)*D[0,1])
    M,P,Q=odd(data)
    sol=gauss(M+P,Q)
    tr=tr2=None
    for (i,j),v in sol.items():
        if i==j:tr=add(tr,v)
        tr2=add(tr2,mul(v,sol.get((j,i))))
    assert not add(tr,rat(-4*(r1+r2))),k
    assert not add(tr2,rat(-4*(r1**2+r2**2))),k
    return k

if __name__=='__main__':
    import multiprocessing
    basis()
    with multiprocessing.Pool(3) as pool:
        assert set(pool.map(test,range(64),chunksize=1))==set(range(64))
    print('basis 8 8, traces 64, traces of squares 64')
```

```text
basis 8 8, traces 64, traces of squares 64
```
