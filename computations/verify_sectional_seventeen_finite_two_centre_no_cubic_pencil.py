"""Verify the vertical-tail restriction for a seven-simple cubic axis and the profile count."""
from collections import Counter
from itertools import product

import verify_sectional_seventeen_matched_finite_vertex_profiles as vertex


def plus(a,b,scale=1):
    return tuple(x+scale*y for x,y in zip(a,b))


def intersection(a,b):
    return a[0]*b[0]-sum(x*y for x,y in zip(a[1:],b[1:]))


def inspect(parts, cubic):
    h,*points = [tuple(int(i==j) for j in range(10)) for i in range(10)]
    e,e0 = points[:8],points[8]
    K = (-3,)+(1,)*9
    common,chains = [],[]
    start = 0
    for b,(t,v) in enumerate(parts):
        eps = v-int(b==0)
        n = 2*t+eps
        chain = list(range(start,start+n))
        chains.append(chain)
        common.extend(chain[:t+eps]); start += n
    assert start == 8 and len(common)==5
    P = plus(tuple(3*x for x in h),e0,-1)
    for ci in common:
        P = plus(P,e[ci],-1)
    j, = [i for i,w in enumerate(cubic[1]) if not w]
    G = plus(h,e[j],-1)
    assert intersection(G,G)==0 and intersection(K,G)==-2
    assert 1+intersection(P,G) == 4-int(j in common)
    if j in common:
        return
    chain, = [chain for chain in chains if j in chain]
    assert chain[-1]==j
    a = max(i for i in chain if i in common)
    remaining = G
    for k in reversed(range(a,j)):
        prior = plus(e[k],e[k+1],-1)
        assert intersection(remaining,prior)==-1
        remaining = plus(remaining,prior,-1)
    T = plus(e[a],e[j],-1)
    assert plus(remaining,T)==G
    assert [intersection(T,T),intersection(K,T),intersection(P,T),
            intersection(remaining,T)] == [-2,0,1,1]


def main():
    counts=Counter()
    for x,parts in vertex.profiles():
        if x!=2:
            continue
        choices = [f for f in vertex.labels() if vertex.geometrical_degrees(parts,x,f)==(1,0)]
        degrees=set()
        for f,g in product(choices,repeat=2):
            if f[0]*g[0]-sum(a*b for a,b in zip(f[1],g[1])) != 4:
                continue
            degrees.add(tuple(sorted((f[0],g[0]))))
            for q in (f,g):
                if q[0]==3:
                    inspect(parts,q)
        counts[tuple(sorted(degrees))]+=1
    assert dict(counts)=={():8,((2,3),):4,((2,2),(2,3)):10}
    print('Verified the vertical obstruction and the reduction from fourteen profiles to ten.')


if __name__=='__main__':
    main()
