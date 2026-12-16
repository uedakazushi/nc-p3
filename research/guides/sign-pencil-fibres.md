# 割線と接線の射影群と通常表示

[全通常ファイバー](../../sections/graded_sign_pencil_fibres.tex)の座標で検算する。
固定源の表示と全次数AS条件は BASELINE の固定入力である。
以下では本文で正規化した二平面と二次形式から切断を復元する。
Kronecker 積の順序は UV 側と VU 側で揃え、Lie 作用の計算だけ VU を通常順に戻す。

係数体は有理数体に i と √2 を加えた体である。
一般の割線の式では s, h を独立に扱える恒等式で奇数右下を規格化する。
接線では b、例外曲線では a を変数とする。
体積形式では三つの非零語を辞書式に取ることで 3! を払い、
四位置ごとの残りの文字を XOR で得る。
二つの共変行列の検査は多項式環で行い、固有値の衝突を全特殊値で同時に判定する。
最後の軸では s と h が非零なので c²+1 の消去で除数は消えない。
根の選択に依存する位置倍率には z²=i を用いる。

~~~sh
python3 - <<'PY'
import sympy as s
from itertools import product
s0,h,a,b,c,g=s.symbols('s h a b c g')
J=s.Matrix([[0,1],[-1,0]])
H=s.Matrix([[0,1],[1,0]])
I=s.eye(2)
ii=s.I
kron=s.kronecker_product
def data(u,v,d,e,tangent=False):
    if tangent:
        E=s.Matrix([[1,0],[0,1],[0,1],[0,0]])
        P=s.diag(1,1,-1,1)*E
        B=s.diag(-1,1)
        T=s.diag((d*d+1)/(2*d),d)
    else:
        E=s.eye(4)[:,[0,3]]
        P=s.eye(4)[:,[1,2]]
        B=u*I+v*H
        T=d*I+e*H/2
    X,Y=J.reshape(4,1),T.reshape(4,1)
    F=kron(J,J)+X*Y.T+Y*X.T
    C=E*B*P.T
    M=s.Matrix(4,4,lambda i,j:-C[2*(i%2)+j//2,2*(i//2)+j%2])
    return E,P,B,F,M,C
def top(u,v,d,e,tangent=False):
    E,P,B,F,M,C=data(u,v,d,e,tangent)
    ev=F.row_join(M).col_join(M.T.row_join(M.T*F.inv()*M))
    od=(E*J*E.T).row_join(C).col_join((-C.T).row_join((-1 if tangent else 1)*P*J*P.T))
    W={}
    for A,R in [('00 01 10 11 22 23 32 33',ev),('02 03 12 13 20 30 21 31',od)]:
        for i,x in enumerate(A.split()):
            for j,y in enumerate(A.split()):
                W[x+y]=s.cancel(R[i,j])
    return W
def move(W,powers,perms):
    return {''.join(str(P[int(j)]) for P,j in zip(perms,key)):
        val*s.prod(V[int(j)] for V,j in zip(powers,key)) for key,val in W.items()}
def same(A,B):
    assert all(s.cancel(A.get(key,0)-B.get(key,0))==0 for key in A.keys()|B.keys())
for tangent in (False,True):
    E,P,B,F,M,C=data(s0,h,b if tangent else a,c,tangent)
    X=s.Matrix(2,2,s.symbols('x0:4'))
    Y=s.Matrix(2,2,s.symbols('y0:4'))
    K=g*kron(I,X)*F+kron(Y,I)*M.T
    N=kron(X,I)*F+g*kron(I,Y)*M.T
    Z=s.Matrix.vstack(K[3,:],K[1,:]-K[2,:]) if tangent else K[[1,2],:]
    det=s.factor(s.Matrix(list(Z)).jacobian(list(X)+list(Y)).det())
    expected=b**4 if tangent else h*h*s0*s0*(a*a-1)**2
    assert s.cancel(det/(g**4*expected)) in [1,-1]
    if not tangent:
        R=H*P.T*N-B.T*J*E.T*K
        p,q=s.symbols('p q')
        repl=dict(zip(list(X)+list(Y),[p,a*p,-a*q,q,a*g*q/s0,-p/(g*s0),-q/(g*s0),-a*g*p/s0]))
        for z,f in [(R[0,0],g*g*h*p-(2*g*g*s0+a*g+s0)*q),
                    (R[1,3],(2*g*g*s0+a*g+s0)*p-g*g*h*q)]:
            assert s.rem(s.cancel(g*z.subs(repl)-f),a*a-1,a)==0
    W=top(s0,h,b if tangent else a,c,tangent)
    f=ii if tangent else 1
    T=[[1,-1,f*(-1)**j,-f*(-1)**j] for j in range(4)]
    same(move(W,T,[range(4)]*4),top(s0,h,-b if tangent else -a,c,tangent))
W=top(s0,h,a,0)
L=[1,-1,ii,-ii]
same(move(W,[L]*4,[[1,0,3,2]]*4),W)
T=[[L[j]**(k%2)*ii**(j//2)*(-1)**((j//2)*int(k in [1,2])) for j in range(4)] for k in range(4)]
same(move(W,T,[[j^(k%2)^(j//2) for j in range(4)] for k in range(4)]),top(ii*h,-ii*s0,-a,0))
print('Lie and twists verified')

def opp(W):
    B=list(product('0123',repeat=2))
    return s.Matrix([[W.get(i+j+k+l,0) for j,l in B] for i,k in B])
def pro(W):
 keys=[l for l,v in W.items() if v!=0]
 first={(x,y) for x,y in product(keys,repeat=2) if all(i!=j for i,j in zip(x,y))}
 pairs={}
 for x,y in first:
  for z in keys:
   if (x,z) not in first or (y,z) not in first:continue
   if not x<y<z:continue
   l=''.join(str(int(i)^int(j)^int(k)) for i,j,k in zip(x,y,z))
   sign=(-1)**sum(i>j for r in zip(l,x,y,z) for m,i in enumerate(r) for j in r[m+1:])
   pairs.setdefault(l,[]).append((sign,x,y,z))
 return pairs
def fast(W,prod):
 V={l:s.expand(sum(e*W[x]*W[y]*W[z] for e,x,y,z in t)) for l,t in prod.items()}
 M=(opp(W)*opp(V).T).applyfunc(s.expand)
 return M
W=top(1/s.sqrt(2),ii/s.sqrt(2),a,0)
d=4*a*a-1
A={l:s.cancel(d*v) for l,v in W.items()}
M=fast(A,pro(A))
M2=M*M
Z=s.Matrix(4,4,lambda i,j:sum(M2[i*4+k,j*4+k] for k in range(4))).applyfunc(s.expand)
Z3=M2.applyfunc(s.expand)*M
Z3=s.Matrix(4,4,lambda i,j:sum(Z3[i*4+k,j*4+k] for k in range(4))).applyfunc(s.expand)
for A in [Z,Z3]:
    assert A==s.diag(A[0,0]*I,A[2,2]*I+A[2,3]*J)
for e in [1,-1]:
    gap=[A[0,0]-A[2,2]+ii*e*A[2,3] for A in [Z,Z3]]
    assert s.cancel(s.gcd(*gap)/(a*d**7)) in [2,-2]
assert s.expand(Z[0,0]-Z[2,2]-64*a*a*d**7)==0
exps=[[0,0,0,0],[0,2,3,1],[0,0,2,2],[0,2,1,3]]
T=[[ii**z for z in row] for row in exps]
S=[[j^(1^(k%2)^(j//2)) for j in range(4)] for k in range(4)]
same(move(W,T,S),W)
R=[]
for n in range(4):
    R.append(s.eye(4) if n==0 else R[-1]*s.Matrix.hstack(*(s.eye(4)[:,j]*T[n-1][j] for j in range(4)))[S[n-1],:].inv())
def trans(j,m):
    return next((i,m[i,j]) for i in range(4) if m[i,j])
P=[[trans(j,m)[0] for j in range(4)] for m in R]
F=[[trans(j,m)[1] for j in range(4)] for m in R]
V=move(W,F,P)
same(V,{l[1:]+l[0]:v for l,v in V.items()})
print('Covariant and cyclic root verified')

# s^2-h^2=1 and c^2+1=-h^2/s^2 on A=0
W=top(s0,h,0,c)
perms=[[0,1,3,2],[0,1,2,3],[1,0,2,3],[1,0,3,2]]
rows=[[0,0,7,5],[0,6,1,1],[0,0,1,7],[0,2,7,3]]
z=s.Symbol('z')
m=s.Matrix([[1,0,-1],[-ii*c,-1,h/s0],[ii*h/s0,ii,1/s0]])
for l in map(''.join,product('0123',repeat=4)):
    v=W.get(l,0)
    u=[P[int(j)] for P,j in zip(perms,l)]
    i,j,k,t=u
    p,q=i^j,i^t
    want=m[p,q]*(-1)**((i//2)*((i^k)%2)) if k==i^p^q and max(p,q)<3 else 0
    n=sum(int(j)//2 for j in l)
    if n%2:
        assert v==want==0
        continue
    e=sum(Y[j] for Y,j in zip(rows,u))
    val=s.cancel(v*s0**(-(n//2))*z**(e%2)*ii**(e//2)-want)
    num,den=val.as_numer_denom()
    assert s.rem(num,s0*s0*c*c+s0*s0+h*h,c)==0
    assert not den.has(z)
print('All 256 Walsh coefficients verified')
PY
~~~
