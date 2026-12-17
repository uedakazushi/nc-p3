# 節点四次の向きと共通倍率

[主原稿](../../sections/nodal_cycle_shift.tex)。[純四角形](reflected-quadrangle.md)の結果と併せて、ねじれ三次曲線と割線の節点交換を排除する。次の Python 3 と SymPy の検算は八通りの貼合せを尽くす。係数体は有理数体で、整数行列から分母を払った核基底を取る。四係数の規格化を assert で確認する。最後の対だけ逆数で読み、割線の式の次数は 0,3,6 に振り直す。

出力は貼合せの三符号と、階数八を強制する小行列式を P の二乗で割った値。最初の符号だけが自由な二例では代わりに、七次小行列式の最大公約因子を使った後の対称行列の行列式を出す。局所環の議論では純曲線上での単純固定と点グラフ全体での固定長を区別する。

```python
from itertools import product
from sympy import Matrix, symbols, factor, zeros
def kernel(l,D,K):
    q=[l*D**j*K**(j*(j-1)//2) for j in range(4)]
    E={}
    for col,w in enumerate(product(range(4),repeat=4)):
        for i in range(4):
            a,b,c,d=w[i:]+w[:i]
            deg=a+(b if i!=3 else 3-b)
            r=q[i]**(a==3)*q[(i+1)%4]**(b==3)
            E.setdefault((i,c,d,deg),{})[col]=r
            if a in (0,3) and b in (0,3):
                E.setdefault((i,c,d,deg+7),{})[col]=1
    from sympy.polys.matrices import DomainMatrix
    from sympy import ZZ
    N=DomainMatrix({i:row for i,row in enumerate(E.values())},(len(E),256),ZZ).nullspace().to_Matrix()
    return [Matrix(4**2,4**2,v) for v in N.tolist()]
for l,D,K in product((1,-1),repeat=3):
    H=kernel(l,D,K)
    X=symbols('a:'+str(len(H)))
    W=sum((h*x for h,x in zip(H,X)),zeros(16))
    from sympy import gcd_list, expand
    J=list(product(range(4),repeat=2))
    R=Matrix([[W[4*d+a,4*b+c] for c,d in J] for a,b in J])
    a,b,c,d=X
    assert (W[3,6],W[4,13],W[6,3],W[1,8])==(-a,D*b,K*c,-l*D*K*d)
    for i,xi in enumerate(X):
        def rot(t):
            u=t[4-i:]+t[:4-i]
            return W[4*u[0]+u[1],4*u[2]+u[3]]
        row=[rot((0,(3 if i!=3 else 0),r,s)) for r,s in J]
        assert all(m in [0,xi,-xi] for m in row)
    ix=[1,2,3,5,6,7,10,11]
    iy=[0,1,2,4,5,6,8,9]
    T=W[ix,ix]
    U=R[ix,iy]
    prod=a*b*c*d
    if D==-1 or K==-1:
        val=factor((T if D==-1 else U).det(method='domain-ge'))
        assert val in [4*prod**2,-4*prod**2]
        print(l,D,K,factor(val/prod**2))
        continue
    def common(M):
        return factor(gcd_list([M.minor(i,j,method='domain-ge')
                                for i,j in product(range(8),repeat=2)])/prod)
    assert common(T)==a-c and common(U)==b-d
    P=W.subs({c:a,d:b})
    S=Matrix([[P[4*i+j,k]+P[4*j+i,k] for k in range(16)] for i,j in J])
    Q=Matrix([[0,0,-1,0],[0,2,0,-l],[-1,0,2,0],[0,-l,0,0]])
    assert S==Q.reshape(16,1)*S[5,:]/2 and S[5,:]!=zeros(1,16)
    print(l,D,K,Q.det())
```

```text
1 1 1 1
1 1 -1 -4
1 -1 1 4
1 -1 -1 4
-1 1 1 1
-1 1 -1 4
-1 -1 1 4
-1 -1 -1 4
```
