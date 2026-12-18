# 分岐列の二つの次数上界と七配置

[主原稿](../../sections/corridor_degree_audit.tex)。下記を /tmp/columns.py に保存し、リポジトリ直下で `PYTHONPATH=computations python3 -P /tmp/columns.py` を実行する。assert を有効にする。標数零の幾何学から得た整数条件を Python の整数で判定する。最後の比較だけが[従来の列挙](../../computations/verify_unrestricted_corridors.py)を読む。

支持集合 F, B は順・逆に中心を持つ位置である。catalogue は次数列、cover はその多重集合、types は端点ごとの主次数を作る。bounds は j 番（0 始まり）の順欠損区間で、最後の項は零。逆列にも同じ手順を使い、順欠損を引く。tot のキー 0 は検査した多重集合5740個、1 と 2 は三次接触の前と後の型割当て836個と781個を数える。巡回と同じ始点を持つ列の順序を忘れると511個と474個、従来法では503個と466個になる。表示する七行は主次数も忘れた候補で、実在する代数の個数を表さない。

差はすべて 121,12321,131 にある。121 の始終点と同じ位相に来る 131 の中央曲線の両欠損が各5なので、型を固定せずに従来の排除を適用できる。残る六配置も含めた幾何学的議論は[分岐排除](../../sections/unrestricted_corridor_exclusion.tex)を参照する。

```python
from itertools import combinations, product
from collections import Counter
from functools import lru_cache

Z=range(4)
supports=[set(u) for n in [2,3,4] for u in combinations(Z,n)]

def opposite(c):
    p,d=c
    return (p+len(d)+1)%4,d[::-1]

def defect(d):
    t=(0,0)+d+(0,0)
    return [e-3*c+3*b-a for a,b,c,e in zip(t,t[1:],t[2:],t[3:])]

def catalogue(p,F,B,cap):
    for m in range(2,21):
        q=(p+m+1)%4
        if q not in B:continue
        slots=[(p+j)%4 for j in range(1,m+1)]
        opts=[(1,) if k in (0,m-1) else (2,3) if k in (1,m-2)
              else range(1,4 if cap[t]==6 else 10) for k,t in enumerate(slots)]
        def walk(i,d,bal):
            if i==m:
                if all((v<=0 or j>1 and (p+j)%4 in B)
                       and (v>=0 or j<m-1 and (p+j+1)%4 in F)
                       for j,v in enumerate(defect(d))):
                    yield p,d
                return
            pos=slots[i]
            for a in opts[i]:
                if bal[pos]<a+slots[i+1:].count(pos):continue
                if i:
                    v=defect(d+(a,))[i-1]
                    if v>0 and (i<=2 or slots[i-2] not in B):continue
                    if v<0 and slots[i-1] not in F:continue
                bal[pos]-=a
                yield from walk(i+1,d+(a,),bal)
                bal[pos]+=a
        yield from walk(0,(),list(cap))

def cover(F,B):
    cap=tuple(6 if (p+2)%4 in F|B else 9 for p in Z)
    def budget(c):
        p,d=c
        return tuple(sum(d[k] for k in range(len(d)) if (p+1+k)%4==j) for j in Z)
    def room(P,N):
        return tuple(cap[j]-max(sum((1 if (t+1)%4 in F else 3) for t in P if (t+2)%4==j)+int((j-1)%4 in P),
                                sum((1 if (t-1)%4 in B else 3) for t in N if (t-2)%4==j)+int((j+1)%4 in N)) for j in Z)
    if min(room(F,B))<0:return
    def local(c):
        p,d=c
        q=opposite(c)[0]
        if any(a>b for a,b in zip(budget(c),room(F-{p},B-{q}))):return False
        for t,x,G,h in [(p,d,F,1),(q,d[::-1],B,-1)]:
            for i in range(2,len(x)):
                if (t+h*(i-1))%4 in G and x[i-1]>2 and (x[i-2]<=2 or i==3):return False
        return True
    data={}
    for p in F:
        data[p]=[c for c in catalogue(p,F,B,cap) if local(c)]
        if not data[p]:return

    pool=sorted(c for group in data.values() for c in group)
    @lru_cache(None)
    def spare(f,b):
        return tuple(x-y for x,y in zip(cap,room(F-{j for j in Z if f[j]},B-{j for j in Z if b[j]})))
    @lru_cache(None)
    def options(f,b):
        ans=[]
        for k,c in enumerate(pool):
            p=c[0]
            q=opposite(c)[0]
            if f[p]==2 or b[q]==2:continue
            u=tuple(n+int(j==p) for j,n in enumerate(f))
            v=tuple(n+int(j==q) for j,n in enumerate(b))
            if any(t<p and not f[t] for t in F):continue
            ans.append((k,u,v,tuple(x+y for x,y in zip(budget(c),spare(u,v)))))
        return ans
    def add(key,f,b,bal,row):
        if sum(x>0 for x in f)==len(F) and sum(x>0 for x in b)==len(B):
            test(row)
        for k,u,v,cost in options(f,b):
            if k<key or any(a<b0 for a,b0 in zip(bal,cost)):continue
            add(k,u,v,tuple(a-b0 for a,b0 in zip(bal,budget(pool[k]))),row+(pool[k],))
    add(0,(0,)*4,(0,)*4,cap,())

tot=Counter()
check=[set(),set()]
sol=set()
def shape(row):
    return min(tuple(sorted(((p+k)%4,d) for p,d in row)) for k in Z)

def types(row,h):
    N=Counter(p for p,d in row)
    for i in N:
        group=[d for p,d in row if p==i]
        if sum(len(d)==2 for d in group)>1:return []
        if sum(defect(d)[1]<0 for d in group)>N[(i+2*h)%4]:return []
    sets=[]
    for a,(p,d) in enumerate(row):
        outside=max(0,N[(p+h)%4]+d[1]-3)
        extra=outside
        force=[]
        for b,(q,w) in enumerate(row):
            for k in range(1,len(w)):
                if (q+h*(k-1))%4!=p or (a==b and k==1):continue
                if w[k]>1 or k==1 or k>1 and w[k-1]>1 and (w[k-2]<=2 or k==3):
                    force.append(w[k])
                else:extra+=1
        if len(force)>1:return []
        sets.append([e for e in range(int(N[p]>1),4) if outside<=3-e and
                     extra<=3-e+int(e==1 and not force) and (not force or force==[e])])
    return list(product(*sets))

def test(row):
    tot[0]+=1
    rev=tuple(map(opposite,row))
    for left,right in product(types(row,1),types(rev,-1)):
        def bounds(cols,es,hs,h):
            N=Counter(p for p,d in cols)
            strict={p for p in N if all(len(d)==2 and max(es[k],hs[k])>=2
                         for k,(q,d) in enumerate(cols) if p==q)}
            for k,(p,d) in enumerate(cols):
                ans=[]
                for j in range(len(d)+1):
                    t=(p+(j+1)*h)%4
                    lo=max(0,N[t]-int(hs[k]==0)) if j==len(d)-2 else 0
                    hi=0 if not N[t] or j>=len(d)-1 else (N[t] if t in strict and
                         (d[j]<=2 or j in [1,len(d)-2]) else 3*d[j])
                    ans.append((lo,hi))
                yield ans
        def match():
            for (p,d),f,b in zip(row,bounds(row,left,right,1),bounds(rev,right,left,-1)):
                for x,(u,v),(l,r) in zip(defect(d),f,reversed(b)):
                    if u>v or l>r or x<l-v or x>r-u:return False
            return True
        if not match():continue
        sig=min(tuple(sorted(((p+j)%4,d,l,r) for (p,d),l,r in zip(row,left,right))) for j in Z)
        check[0].add(sig)
        tot[1]+=1
        def cubics(cols,es):
            return [(p,d[3]-3*d[2]+8) for (p,d),e in zip(cols,es)
                  if len(d)>=4 and e==3 and d[1]==3]
        if any(p==q and a+b>5 for (p,a),(q,b) in product(cubics(row,left),cubics(rev,right))):continue
        check[1].add(sig)
        tot[2]+=1
        if all(d==(1,3,1) for _,d in row) and len(row)==4:
            assert set(left+right)=={3}
        sol.add(shape(row))
for F in supports:
 for B in supports:
    if any((sorted((p+j)%4 for p in F),sorted((p+j)%4 for p in B))<(sorted(F),sorted(B)) for j in Z):continue
    cover(F,B)
print(tot)
for r in sorted(sol):print(r)

print([len(a) for a in check])

# Compare with the labelled matching calculation, including the endpoint types.
import verify_unrestricted_corridors as base
before,after=set(),set()
vectors=[u for u in product(range(3),repeat=4) if u.count(0)<=2]
for f,b in product(vectors,repeat=2):
    if sum(f)!=sum(b):continue
    if any((f[k:]+f[:k],b[k:]+b[:k])<(f,b) for k in Z):continue
    for row in base.enumerate_graph(f,b):
        if not base.incidence_possible(row,f,b):continue
        sig=min(tuple(sorted(((p+j)%4,d,l,r) for p,d,q,l,r in row)) for j in Z)
        before.add(sig)
        if not base.paired_cubic_obstruction(row):after.add(sig)
assert before<=check[0] and after<=check[1]
assert check[0]-before==check[1]-after
def forget(sig):
    return shape([(p,d) for p,d,l,r in sig])
assert set(map(forget,after))==sol and len(sol)==7
print(len(before),len(after),Counter(map(forget,check[1]-after)))
```

```text
Counter({0: 5740, 1: 836, 2: 781})
((0, (1, 1)), (1, (1, 1)), (2, (1, 1)), (3, (1, 1)))
((0, (1, 1)), (1, (1, 1)), (2, (1, 3, 1)))
((0, (1, 1)), (1, (1, 2, 2, 1)), (2, (1, 1)), (3, (1, 2, 2, 1)))
((0, (1, 2, 1)), (1, (1, 2, 1)), (2, (1, 2, 1)), (3, (1, 2, 1)))
((0, (1, 2, 1)), (1, (1, 2, 3, 2, 1)), (2, (1, 3, 1)))
((0, (1, 3, 1)), (0, (1, 3, 1)), (2, (1, 3, 1)), (2, (1, 3, 1)))
((0, (1, 3, 1)), (2, (1, 3, 1)))
[511, 474]
503 466 Counter({((0, (1, 2, 1)), (1, (1, 2, 3, 2, 1)), (2, (1, 3, 1))): 8})
```
