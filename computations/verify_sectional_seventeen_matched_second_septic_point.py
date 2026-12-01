"""Enumerate numerical matched profiles and admissible second old three-centre lines."""
from collections import Counter
from itertools import product

def chains(t_sum, v_sum, previous=(0, 0)):
    if not t_sum and not v_sum:
        yield ()
    for t in range(t_sum + 1):
        for v in range(v_sum + 1):
            if (t,v) == (0,0) or (t,v) < previous:
                continue
            for rest in chains(t_sum-t, v_sum-v, (t,v)):
                yield ((t,v),) + rest

def second_pairs(profile):
    t0,v0 = profile[0]
    if t0 and v0>1:
        return []
    pairs = []
    for counts in product(*(range(t+1) for t,v in profile)):
        if sum(counts) != 2 or counts[0] != t0:
            continue
        if any(r and v for r,(t,v) in zip(counts[1:],profile[1:])):
            continue
        pairs.append(counts)
    return pairs

def dot(left, right):
    return left[0] * right[0] - sum(x * y for x,y in zip(left[1:],right[1:]))


def geometry(profile, selected):
    centres = [(b,j) for b,(t,v) in enumerate(profile) for j in range(1,t+v+1)]
    z = (1,) + tuple(-int(j > sum(profile[b])-selected[b]) for b,j in centres)
    line = (1,) + tuple(-int(j <= selected[b]) for b,j in centres)
    primes = [line]
    coefficients = [1]
    for b,(t,v) in enumerate(profile):
        n = t + v
        w = selected[b]
        for j in range(1,n):
            coefficient = min(j,w) - max(0,j-n+w)
            if not coefficient:
                continue
            prior = (0,) + tuple(int((b,j)==pair) - int((b,j+1)==pair) for pair in centres)
            primes.append(prior)
            coefficients.append(coefficient)
    assert dot(z,z) == -2 and all(dot(z,prime)<=0 for prime in primes)
    assert z == tuple(sum(c*v[i] for c,v in zip(coefficients,primes)) for i in range(7))
    # Starting intersections with J for the old local genus unloading.
    unused = (0,sum(profile[0]))
    adjoint = (4,) + tuple(-int(pair != unused) for pair in centres)
    d = [dot(adjoint,prime) for prime in primes]
    assert dot(adjoint,z)==2
    cost=0
    while max(d)>0:
        i=next(j for j,value in enumerate(d) if value>0)
        cost += d[i] - 1
        d=[a + dot(primes[i],prime) for a,prime in zip(d,primes)]
    assert cost==1
    return primes


rows = Counter()
choices = Counter()
rejected = Counter()
for t0 in range(4):
    for v0 in range(1,4):
        for rest in chains(3-t0,3-v0):
            profile=((t0,v0),)+rest
            c=sum(min(t,v) for t,v in profile)
            if c>2 or (c==2 and t0<v0):
                continue
            pairs = second_pairs(profile)
            v = [v for t,v in profile]
            g = geometry(profile,v)
            for counts in pairs:
                w = [r+int(i==0) for i,r in enumerate(counts)]
                assert sum(min(a,b) for a,b in zip(v,w))==1
                assert sum(max(a,b) for a,b in zip(v,w))==5
                gp = geometry(profile,w)
                assert all(dot(a,b)==0 for a in g for b in gp)
            for x in ([2] if t0==0 else ([3,4] if t0==1 else [3])):
                rows[x, bool(pairs)] += 1
                choices[x,len(pairs)] += 1
                if not pairs:
                    rejected[(x,t0,v0)]+=1
assert choices == {(2,0):4,(2,1):10,(2,2):4,(2,3):4,
                   (3,0):9,(3,1):8,(3,2):2,
                   (4,0):5,(4,1):4,(4,2):2}
assert sum(rows.values())==52
assert sum(count for (x,ok),count in rows.items() if ok)==34
print("52 matched profiles: 18 force old genus four, 34 admit the explicit second-point flag.")
