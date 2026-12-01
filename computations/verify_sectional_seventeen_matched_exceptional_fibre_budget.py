"""Off-conductor fibre capacities for the 52 matched cluster profiles."""
from collections import Counter
from itertools import product,combinations


def clusters(t,v,lower=(0,0)):
    if not t and not v:
        yield ()
    else:
        for a in range(t+1):
            for b in range(v+1):
                if (a,b)!=(0,0) and (a,b)>=lower:
                    for rest in clusters(t-a,v-b,(a,b)):
                        yield ((a,b),)+rest


def data(profile,x):
    T=tuple(t for t,v in profile)
    V=tuple(v for t,v in profile)
    eps=tuple(v-(i==0) for i,v in enumerate(V))
    A=tuple(t+e for t,e in zip(T,eps))
    n=tuple(a+t for a,t in zip(A,T))
    U=list(eps); U[0]+=x-2
    P=sum(t>0 and e==0 and i!=0 for i,(t,e) in enumerate(zip(T,eps)))
    ls=[]
    for K in product(*(range(k+1) for k in n)):
        if sum(K)!=4 or sum(min(z,a) for z,a in zip(K,A))!=3:
            continue
        # To give a new off-D value, avoid, or exhaust, each active chain.
        if any(t and z not in (0,nn) for t,z,nn in zip(T,K,n)):
            continue
        if x>=3 and K[0]:
            continue
        # Its unique intersection with the designated line is a shared centre.
        if sum(min(k,w) for k,w in zip(K,U))!=1:
            continue
        # Old distinct fundamental cycles are disjoint; exactly one of the
        # two distinguished old coefficients on the last eps positions is used.
        if sum(min(max(k-t,0),e) for k,t,e in zip(K,T,eps))!=1:
            continue
        ls.append(K)
    # Two different four-centre lines can contribute different values only
    # if they share an input centre (otherwise they still meet on the blowup);
    # Bezout bounds their common centres by one.
    pair=any(sum(min(a,b) for a,b in zip(k1,k2))==1 for k1,k2 in combinations(ls,2))
    assert not ls and not pair
    M=P+int(x==2)
    return P,ls,M


def rows():
    for t0 in range(4):
        for v0 in range(1,4):
            for cs in clusters(3-t0,3-v0):
                prof=((t0,v0),)+cs
                c=sum(min(t,v) for t,v in prof)
                if c>2 or c==2 and t0<v0:
                    continue
                for x in ([2] if t0==0 else [3,4] if t0==1 else [3]):
                    yield prof,x,data(prof,x)

if __name__=="__main__":
    tab=Counter((x,r[-1]) for p,x,r in rows())
    print(sorted(tab.items()))
    assert tab=={(2,1):2,(2,2):9,(2,3):7,(2,4):4,(3,0):6,(3,1):9,(3,2):4,(4,0):1,(4,1):6,(4,2):4}
    assert sum(tab.values())==52
    assert sum(v for (x,m),v in tab.items() if m<4)==48
    assert sum(v for (x,m),v in tab.items() if m<2)==24
