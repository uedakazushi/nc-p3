# 単冪二つの行列式と重根の全域上界

[主原稿](../../sections/finite_four_edges_unipotent.tex)。[四積が単位](finite-four-edges-identity.md)の場合に続いて、二つの非自明な単冪を扱う。四辺階数1で三割線なしの重根の上界を得る。

リポジトリ直下から Python 3 と SymPy、python-flint を使う。下記を一時ファイルに保存して `PYTHONPATH=computations python3 -P ファイル名` で実行する。[消去](../../computations/verify_two_mark_unipotent.py)と[三段目の列](../../computations/verify_two_mark_one_line.py)を再利用する。冒頭は九つの独立な不定元の有理関数体上で符号込みの行列式を比較する。w.L と w.e は本文の ρ と z。最後の積比較は整数係数多項式の完全一致を検査する。稠密性と全域への延長は本文による。

後半は有理数上で共通入力、(iv)、(ii)、その比を逆にした比較例、(iii)、(i) の順に三段目の階数、定数二列の階数、第二項の縮約の階数、tr(AB−S) を示す。共通入力の核の極化の全列と、三つの線型結合に制限した六列を調べる。係数の17による剰余は小さい整数を選ぶためだけに使う。核基底は SymPy の nullspace が返す順で、自由列を左から選ぶ。

```python
import verify_two_mark_unipotent as w
from sympy import *
from itertools import product
from verify_two_mark_one_line import odd_matrix
a,h,t,rho,c,d,z,p,q=w.a,w.h,w.t,w.L,w.c,w.d,w.e,w.p,w.q
A=Matrix([[a,1],[t*(h+1),h]])
P=Matrix([[1+h+rho*(a-h-t),rho-1],[rho*t,1]])
B=(A.inv()*P).applyfunc(factor)
C=diag(1,c);D=diag(1,d)
S=Matrix([[1,1],[0,1]])*P
u=Matrix([[0,1],[0,1]]);v=Matrix([[-1-p,p],[0,0]])
r=Matrix([[0,1],[0,z]]);s=t*Matrix([[-1-q*z,q],[0,0]])
g=u*A;j=v*C;m=-C.inv()*g*B;i=-A.inv()*j*D
H=(B.inv()*r.T).applyfunc(factor);l=(B*A).T*s*D;k=-D.inv()*r;f=-C.T*l.T*A.inv()
M=w.odd_matrix(A,B,C,D,C*D,S,g,H,i,j,k,l,f,m)

rank,(num,den)=w.eliminate(M)
n0=d0=w.one
for term,power in [(C.det()*D.det()*P.det(),2),(A[1,0]*t*B[0,1],4),((c-1)*(d-1),4),(z*q-p,8)]:
    n1,d1=w.pair(term)
    n0*=n1**power
    d0*=d1**power
assert rank==32 and num*d0==den*n0
print("determinant identity",rank)

def check(a=4,h=2,t=1,rho=2,c=5,d=7,z=2,p=3,swap=False):
    A=Matrix([[a,1],[t*(h+1),h]])
    P=Matrix([[1+h+rho*(a-h-t),rho-1],[rho*t,1]])
    B=A.inv()*P
    C=diag(1,c);D=diag(1,d)
    S=Matrix([[1,1],[0,1]])*P
    if swap:
        A=Matrix([[3,1],[2,4]])
        B=A+eye(2)
        S=Matrix([[1,1],[0,1]])*A*B
    u=Matrix([[0,1],[0,1]]);v=Matrix([[-1-p,p],[0,0]])
    r=Matrix([[0,1],[0,z]]);s=t*Matrix([[-1-p,Integer(p)/z],[0,0]])
    if swap:
        r=Matrix([[1,0],[z,0]])
        s=Matrix([[0,0],[-1-p,Integer(p)/z]])
    g=u*A;j=v*C;m=-C.inv()*g*B;i=-A.inv()*j*D
    H=B.inv()*r.T;l=(B*A).T*s*D;k=-D.inv()*r;f=-C.T*l.T*A.inv()
    M=odd_matrix(A,B,C,D,C*D,S,g,H,i,j,k,l,f,m)
    assert all(not T.det()==0 for T in [A,B,C,D])
    V=Matrix([[H[y,x]*f[w,t]-i[y,w]*g[x,t],k[x,y]*l[t,w]-j[y,w]*m[x,t]] for x,y,w,t in product(range(2),repeat=4)])
    print('rank',M.rank(),V.rank(),'yt',(k*l-m*j).rank(),'tr',(A*B-S).trace(),flush=True)
    assert C*D==D*C and u*v==r*s==zeros(2) and (A*B-S).rank()==(B*A-S).rank()==1
    Pu=u[:,1]*(-v[0,:])
    Pr=r[:,0]*(-s[1,:]) if swap else r[:,1]*(-s[0,:]/t)
    assert (C*(Pu-Pr)).trace()==0 and Pu*Pu==Pu and Pr*Pr==Pr
    if z==1: assert Pu==Pr
    if z*c==d: assert Pu*C*D.inv()==C*D.inv()*Pr
    assert V.rank()==2 and M.rank()==24
    if swap:
        assert A*B==B*A
    else:
        assert ((k*l-m*j)==zeros(2))==(rho==0 or z*c==d)
    return M,V

M,V=check()
check(rho=0)
check(z=Rational(7,5))
check(z=Rational(5,7))
check(swap=True)
check(z=1)
def q(n):
    blocks=[n[4*i:4*i+4,:].reshape(2,2) for i in range(8)]
    X,Y,Z,T=[blocks[2*i:2*i+2] for i in range(4)]
    return Matrix([(X[x]*Z[w]-Z[w]*X[x])[y,t]+(Y[y]*T[t]-T[t]*Y[y])[x,w] for x,y,w,t in product(range(2),repeat=4)])
N=M.nullspace()
Q=Matrix.hstack(*[q(n+m)-q(n)-q(m) for i,n in enumerate(N) for m in N[i:]])
assert Q.rank()==Q.row_join(V).rank()==7
print('Q',Q.rank(),Q.row_join(V).rank())
for trial in [1]:
    T=[sum((((i+3)**(j+trial)%17-8)*n for i,n in enumerate(N)),0*N[0]) for j in range(3)]
    R=Matrix.hstack(*[q(n+m)-q(n)-q(m) for i,n in enumerate(T) for m in T[i:]])
    assert R.rank()==6
    print('three variables',R.rank())
```

```text
determinant identity 32
rank 24 2 yt 2 tr -2
rank 24 2 yt 0 tr 0
rank 24 2 yt 0 tr -2
rank 24 2 yt 2 tr -2
rank 24 2 yt 2 tr -16
rank 24 2 yt 2 tr -2
Q 7 7
three variables 6
```
