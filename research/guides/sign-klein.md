# 四元群の色座標による二対二符号三源の比較

[通常ファイバー](../../sections/graded_sign_klein.tex)で用いる新しい四位置座標で検算する。
以下は反対切断の不変式、核、全置換、捩れ共役後の巡回と合流を再現する。
文字番号の加法は XOR である。DS1 の根を r とし、係数域は有理数体に i を加えた体上で r を可逆にした Laurent 環である。

外部の通常表示との照合では、固定出典と基底を thm:signed-three-sources-negative-component に従って選ぶ。
SI4 は u=v の被覆で z+u を反転する有理チャート、SS1 は C,D,E の有理関数体、DS1 は h の有理関数体で行った。
六平面を行列 G の行に並べる。全256語の列を (G 転置と G 転置の Kronecker 積) に未知列を掛けて作り、
第一文字が前二文字のどちらかなら一回転で負、他なら正という256本の線型式の核を取る。
得た直線に四位置の基底変換を行い、下の各 form の最初の非零成分に合わせる。
SI4 は偶数・奇数の切断自体が与えられるためそれを直接使ってもよい。
DS1 では h=1/(4r²) で、後二文字の登場が 2n 回ならさらに (2r) の負 n 乗を掛ける。
外部の関係表はここに収めない。内部の四位置計算は次のブロックだけで再実行できる。

~~~sh
python3 - <<'PY'
import sympy as s
from itertools import product, permutations
from collections import Counter
from sympy.polys.matrices.normalforms import smith_normal_decomp
from sympy.polys.matrices import DomainMatrix
from sympy.matrices.normalforms import hermite_normal_form
r=s.Symbol('r',nonzero=True)
def opp(W):
    B=list(product('0123',repeat=2))
    return s.Matrix([[W.get(i+j+k+l,0) for j,l in B] for i,k in B])
keys='0001 0023 0032 0111 0122 0133 0203 0212 0221 0313 0331 1123 1132 1213 2223 2333'.split()
def form(F):
 W={}
 for key,b in zip(keys,F,strict=True):
  for j in range(4):
   W[key]=s.sympify(b)
   b*=(-1 if key[0]<'2' else 1)
   key=key[1:]+key[0]
 return W
def dsrep(r):
 i=s.I
 return form([1,-r,r,1,r,-r,i*r,i*r,-r,-i*r,r,-r,r,-i*r,-1,1])
def ssrep(c,d,e):
 return form([2+2*c,1,1,2-2*c,1,1,1,1,1,-1,1,-1,-1,-1,d+e,d-e])
def sirep(a,t,u,z):
 return form([1,-a,-a,-1,1,1,t+u,z-a*t,1,z+a*t,1,a,a,u-t,-a,-a])
def co(W):
 V={};P=list(permutations(range(4)))
 for a,b,c,d in product(P,repeat=4):
  if a[0]^b[0]^c[0]^d[0]!=1 or a[1]^b[1]^c[1]^d[1]!=1 or a[2]^b[2]^c[2]^d[2]!=1:continue
  e=(-1)**sum(x>y for t in [a,b,c,d] for j,x in enumerate(t) for y in t[j+1:])
  ijkl=[''.join(map(str,z)) for z in zip(a,b,c,d)]
  V[ijkl[0]]=V.get(ijkl[0],0)+e*W[ijkl[1]]*W[ijkl[2]]*W[ijkl[3]]/6
 M=opp(W)*opp(V).T
 print(M.trace()/4,s.Matrix([sum((M*M)[4*i+j,4*i+j] for j in range(4)) for i in range(4)]).T)
for F in [sirep(2,2,-4,5),ssrep(2,3,5)]:co(F)
O=opp(dsrep(r))
a,b=(1/r+r)/2,(1/r-r)/2
m,n,p,q=s.symbols('m n p q')
V=s.Matrix([[m,-s.I*(a*p+b*q),0,0],[s.I*(b*p+a*q),m,0,0],[0,0,n,p],[0,0,q,n]])
assert (O*V.reshape(16,1)).applyfunc(s.expand).is_zero_matrix
for j in range(4):
    B=O.extract([4*i+(i^j) for i in range(4)],[4*i+(i^j^1) for i in range(4)])
    if j==0:assert B.extract([0,2],[0,1]).det()==-2*s.I*r
    elif j==1:assert B.extract([0,1],[0,2]).det()==2*s.I*r
    else:assert s.expand(B.det())==-16*r**4

L=list(product(range(4),repeat=3))
L=[(i,j,k,1^i^j^k) for i,j,k in L]
W={tuple(map(int,k)):v for k,v in dsrep(r).items()}
def exp(v):
    return next((int(v.has(r)),i) for i in range(4) if v==s.I**i*r**int(v.has(r)))
F={k:exp(v) for k,v in W.items()}
M=s.Matrix([[int(k[j]==i) for j in range(4) for i in [1,2,3]]+[1] for k in L])
D,R,S=(x.to_Matrix() for x in smith_normal_decomp(DomainMatrix.from_Matrix(M)))
assert R*M*S==D and list(D.diagonal())==[1]*11+[2]*2
hist=Counter()
for e,i,j,k in product(range(2),range(4),range(4),range(4)):
    v=(i,j,k,i^j^k)
    def perm(l):return tuple(u^w^(e*(u//2)) for u,w in zip(l,v))
    N=s.Matrix([[F[perm(l)][0],-F[l][0],F[perm(l)][1]-F[l][1]] for l in L])
    Z=(R*N)[13:,:].col_join(s.Matrix([[0,0,4]]))
    H=hermite_normal_form(Z.T).T
    hist[str(H.tolist())]+=1
    if H[0,0]==-2 and H[-1,2]==4:assert e==0 and len(set(v))==1
print(hist)

# g=A^x B^y D^d. position j, letter u
def act(x,y,d,j,u):
    factor=1
    if y:
        factor*=(-s.I)**(u//2)
        u^=2
        if j%2:factor*=(-1)**(u//2+u%2)
    if x:
        factor*=(-s.I)**(u//2)
        u^=1
        if j%2:factor*=(-1)**(u//2)
    return u,factor*(-1)**(d*(u//2))
for x,y,d in product(range(2),repeat=3):
    transformed={}
    ratios=set()
    for l,val in W.items():
        z,c=zip(*(act(x,y,d,j,u) for j,u in enumerate(l)))
        ratios.add(s.cancel(val*s.prod(c)/W[z]))
        dest=[]
        for j,u in enumerate(l):
            for k in reversed(range(j)):
                u^=x+2*y
                val/=act(x,y,d,k,u)[1]
            dest.append(u)
        transformed[tuple(dest)]=val
    assert len(ratios)==1
    assert len({s.cancel(transformed[l[1:]+l[:1]]/v*(-1)**(l[0]//2)) for l,v in transformed.items()})==1
    if y:
        b=(-1)**d*s.I**x
        u=(-1)**d*s.I**(1-x)/r
        target=sirep(1,0,u,(-1)**x*u)
        for l,v in transformed.items():
            k="".join(str(j^2) for j in l)
            n=sum(1-j//2 for j in l)
            assert s.expand(v*b**(n//2)+s.I*r*target[k])==0
    if (x,y,d)==(1,0,0):
        target=ssrep(0,0,-1/(2*r**2))
        ratios=set()
        for l,v in transformed.items():
            k=''.join('2310'[j] for j in l)
            n=sum(j//2 for j in l)
            c=(2*s.I*r)**(n//2)*(-1)**l.count(3)
            ratios.add(s.cancel(target[k]/(c*v)))
        assert len(ratios)==1
print("All group, rotation and overlap checks passed")
PY
~~~

色別の四つの小行列式は r の単項式である。整数格子の HNF は列を生成元とするため転置して用いる。
V の四変数が独立なので核の次元は全域で四である。
体積形式の三重縮約では総文字が一の条件を先に使っており、四つの置換で各列に全ての文字が出るため残る一語も同じ総文字を持つ。
