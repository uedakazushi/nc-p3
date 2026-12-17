# 有限窓の射影照合と二十印の重み

[主原稿](../../sections/finite_mark_rows.tex)。[印付き窓の持上げ](../../computations/verify_twenty_mixed_bracket_invariants.py)と[二印の三次条件](../../computations/verify_two_mark_dominance.py)を使う。既存の十四桁の検査で使った積表の復元を二桁で主張するものではない。

リポジトリ直下で次のブロックを PYTHONPATH=computations python3 -P - の標準入力に与える。Python 3、NumPy、SymPy、python-flint を用いる。最初の持上げは既存の精度で行い、全評価を四桁に落とす。積と行列式は任意精度整数で取り、階数計算で共通因子を除いた後は法を一桁ずつ下げる。normal は第一印、第二印、補空間の順に枠を取り、第一印の反対対合を単位にし第二印での二行二列部分の外を零にする。odd では G,Q,F,P の順で四つの三階配列を並べ、位置ごとに法方向を三個取った交換子を読む。

最初の表は交互評価と最小二次小行列式の付値、続いて各位置の四点行列式、三次条件の第二十八単因子。ABCD 以下は付値0から4以上までの度数。桁数ごとの四列は行多重集合、平方和、c と順序なしの b,b' の組、二辺全体での b の値の種類数。最後に二つの反対積と反対切断の単因子を求め、三次補間の微分を直接計算して c と照合する。

```python
from verify_twenty_mixed_bracket_invariants import (
    np, sp, tensor, lift, lift_points, configurations, P, reduced)
DIGITS=4
MOD=P**DIGITS
def apply_frame(t,u,i):
    return np.moveaxis(np.tensordot(u,t,axes=(1,i)),0,i)%MOD
from collections import Counter
from itertools import combinations, permutations
print('p, digits',P,DIGITS)
def val(a):
    a=int(a)%MOD
    if not a:return DIGITS
    n=0
    while a%P==0:a//=P;n+=1
    return n
w=tensor(lift())
odd,first,third=configurations()
pts=np.stack([lift_points(w,m) for m in zip(first,odd,third,odd)])%MOD
w=w%MOD
cs=Counter()
for a,b in permutations(pts,2):
    v=a[1]@((a[0]@w.reshape(4,-1)).reshape(4,4,4)@a[3])@a[2]
    assert v%MOD==0
    v=b[1]@((a[0]@w.reshape(4,-1)).reshape(4,4,4)@b[3])@a[2]
    mat=(a[0]@w.reshape(4,-1)).reshape(4,4,4).transpose(0,2,1)@b[2]
    ss=min(val(u*z-vv*y) for a1,a2 in combinations(mat,2) for (u,vv),(y,z) in combinations(zip(a1,a2),2))
    cs[val(v),ss]+=1
print(cs)
def dets(p):
    v=np.array(list(combinations(p,4)),dtype=object)
    d=sum((-1)**sum(i>j for i,j in combinations(sig,2))*np.prod(v[:,range(4),sig],axis=1) for sig in permutations(range(4)))%MOD
    return Counter(map(val,d))
for i in range(4):print(i,dets(pts[:,i,:]))
def normal(t,a,b):
    for n in range(4):
        z=next(np.stack([a[n],b[n],r,s]) for r,s in combinations(np.eye(4,dtype=object),2)
               if len(reduced(np.stack([a[n],b[n],r,s])%P)[1])==4)
        t=apply_frame(t,z,n)
    for n in range(2):
        m=np.moveaxis(t,(n,n+2),(0,1))[1:,1:,0,0]
        u=np.eye(4,dtype=object)
        u[2:,1]=-m[1:,0]*pow(int(m[0,0]),-1,MOD)%MOD
        t=apply_frame(t,u,n)
        v=sp.Matrix(u[1:,1:]@m)
        u[1:,1:]=np.array(v.adjugate().T,dtype=object)*pow(int(v.det()),-1,MOD)%MOD
        t=apply_frame(t,u,n+2)
    for n in range(4):
        v=np.moveaxis(t,n,0)
        ix=[1]*3
        ix[(n+2)%4-int(n<2)]=0
        u=np.eye(4,dtype=object)
        u[2:,0]=-v[(slice(2,None),*ix)]
        t=apply_frame(t,u,n)
    return np.stack([t[1:,1:,0,1:],t[1:,1:,1:,0].transpose(1,0,2),
                     t[0,1:,1:,1:].transpose(1,0,2),t[1:,0,1:,1:].transpose(2,0,1)])
def odd(V):
    U=np.tile(V,(33,1,1,1,1))
    U[:, :, 1:,1:,1:]=np.vstack([np.zeros(32,dtype=object),np.eye(32,dtype=object)]).reshape(33,4,2,2,2)
    G,Q,F,R=U.transpose(1,0,2,3,4)
    def mul(a,b):
        return (a[:,:,None,:,:]@b[:,None,:,:,:]).transpose(0,1,3,2,4)
    aa=mul(G,F)-mul(F,G).transpose(0,3,2,1,4)
    bb=mul(Q,R).transpose(0,2,1,4,3)-mul(R,Q).transpose(0,2,3,4,1)
    T=(aa+bb)%MOD
    M=T.reshape(33,81)[:,np.count_nonzero(list(np.ndindex(3,3,3,3)),axis=1)==3]
    assert not np.any(M[0])
    return M[1:].T
stats=Counter()
spectra=[]
def det(t):
    return int(t[0,0]*t[1,1]-t[1,0]*t[0,1])
def adj(t):
    return (t.trace()*np.eye(2,dtype=object)-t)%MOD
def check(t,a,b):
    V=normal(t,a,b)
    (A,g,h),(C,j,k),(B,f,i),(D,l,m)=[(t[0,1:,1:],t[1:,0,1:],t[1:,1:,0].T) for t in V]
    assert not np.any(V[:,:,0,0]) and not np.any(V[:,0,:,0]) and not np.any(V[:,0,0,:])
    R=(C@D+g@i)%MOD
    S=(A@B+j@m)%MOD
    assert not any(det(U)%P==0 for U in (R,S))
    checks=[R-D@C-h.T@f.T,S-B@A-k.T@l.T,A@i+j@D,B@h+k.T@D.T,f@A+C.T@l.T,g@B+C@m]
    assert not np.any(np.array(checks)%MOD)
    E=R@adj(C@D)%MOD
    W=R@adj(D@C)%MOD
    assert (det(E)-det(W))%MOD==0
    c=det(C@D)*pow(det(R),-1,MOD)%MOD
    b0=(1+c-E.trace()*pow(det(R),-1,MOD))%MOD
    b1=(1+c-W.trace()*pow(det(R),-1,MOD))%MOD
    spectra.append((c,b0,b1))
    for name,values in [('ABCD',[A,B,C,D]),('blocks',[g,h,i,f,j,k,l,m])]:
        stats[name,max(val(det(t)) for t in values)]+=1
    stats['disc',max(val(t.trace()**2-4*det(t)) for t in (E,W))]+=1
    stats['diff',val(E.trace()-W.trace())]+=1
    X=V[:,1:,1:,1:].flatten()
    M=odd(V)
    assert not np.any((M@X)%MOD)
    assert min(map(val,X))<DIGITS
    r=0
    for k in range(28):
        while not np.any(M%P):
            if not np.any(M):return k,r
            M=M//P
            r+=1
        i,j=np.argwhere(M%P!=0)[0]
        M[[0,i]]=M[[i,0]]
        M[:,[0,j]]=M[:,[j,0]]
        m=P**(DIGITS-r)
        M=(M[1:,1:]-M[1:,:1]*pow(int(M[0,0]),-1,m)*M[:1,1:])%m
    return 28,r
ranks=Counter(check(w,a,b) for a,b in permutations(pts,2))
assert ranks=={(28,1):224,(28,2):144,(28,3):12}
print(ranks)
for name in ['ABCD','blocks','disc','diff']:
    print(name,[stats[name,i] for i in range(5)])
for h in range(1,5):
    m=P**h
    B=np.array(spectra,dtype=object).reshape(20,19,3)%m
    print(h,len({tuple(sorted(s)) for s in B[:,:,0]}),
          len(set(sum((B[:,:,0]**2).T)%m)),
          len({tuple(sorted(s[1:]))+(s[0],) for s in B.reshape(380,3)}),
          len({s[j] for s in B.reshape(380,3) for j in (1,2)}))
    if h>=2:assert len({tuple(sorted(s)) for s in B[:,:,0]})==20
for j in range(3):
    print('weight',j,[sum(val(s[j])==i for s in spectra) for i in range(5)])
    T=dict(zip(permutations(range(20),2),spectra))
    assert all(T[i,jj][j]==T[jj,i][j] for i,jj in T)
def piv(M):
    v=[]
    r=0
    M=M.copy()%MOD
    while M.size and np.any(M):
        while not np.any(M%P):
            M=M//P
            r+=1
        i,j=np.argwhere(M%P!=0)[0]
        M[[0,i]]=M[[i,0]]
        M[:,[0,j]]=M[:,[j,0]]
        m=P**(DIGITS-r)
        M=(M[1:,1:]-M[1:,:1]*pow(int(M[0,0]),-1,m)*M[:1,1:])%m
        v.append(r)
    return v
for j in [0,1]:print('products',j,piv(np.stack([np.kron(u[j],u[j+2]) for u in pts])))
print('opposite',piv(w.transpose(0,2,1,3).reshape(16,16)))
from itertools import combinations_with_replacement
cols=list(combinations_with_replacement(range(4),3))
for n in range(4):
    v=pts[:,n,:]
    D=np.stack([v[:,i]*v[:,j]*v[:,k] for i,j,k in cols],axis=1)%MOD
    A=np.hstack([D,np.eye(20,dtype=object)])
    for i in range(20):
        j=next(j for j in range(i,20) if A[j,i]%P)
        A[[i,j]]=A[[j,i]]
        A[i]=A[i]*pow(int(A[i,i]),-1,MOD)%MOD
        A=(A-(A[:,i:i+1]-np.eye(20,dtype=object)[:,i:i+1])*A[i])%MOD
    assert not np.any((D@A[:,20:]-np.eye(20,dtype=object))%MOD)
    H=np.zeros((20,20),dtype=object)
    for (i,j,k),row in zip(cols,A[:,20:]):
        for a,b,c in [(i,j,k),(j,k,i),(k,i,j)]:
            H+=np.outer(v[:,a]*v[:,b],v[:,c]*row)
    H=(H-3*np.eye(20,dtype=object))%MOD
    assert not np.any((H@H-9*np.eye(20,dtype=object))%MOD)
    assert all(H[i,j]*H[j,i]%MOD==s[0] for (i,j),s in T.items())
    print('cubic',n,'ok')
```

```text
p, digits 1009 4
Counter({(0, 0): 332, (0, 1): 48})
0 Counter({0: 4401, 1: 444})
1 Counter({0: 3917, 1: 928})
2 Counter({0: 4401, 1: 444})
3 Counter({0: 3917, 1: 928})
Counter({(28, 1): 224, (28, 2): 144, (28, 3): 12})
ABCD [332, 48, 0, 0, 0]
blocks [236, 144, 0, 0, 0]
disc [144, 0, 236, 0, 0]
diff [0, 0, 108, 272, 0]
1 2 2 6 5
2 20 17 162 115
3 20 20 190 190
4 20 20 190 380
weight 0 [332, 0, 48, 0, 0]
weight 1 [236, 0, 144, 0, 0]
weight 2 [236, 0, 144, 0, 0]
products 0 [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
products 1 [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1]
opposite [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1]
cubic 0 ok
cubic 1 ok
cubic 2 ok
cubic 3 ok
```
