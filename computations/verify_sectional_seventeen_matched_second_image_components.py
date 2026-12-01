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

configuration_table = Counter()
flag_table = Counter()
axis_table = Counter()
for t0 in range(4):
    for v0 in range(1,4):
        for rest in chains(3-t0,3-v0):
            profile=((t0,v0),)+rest
            c=sum(min(t,v) for t,v in profile)
            if c>2 or (c==2 and t0<v0):
                continue
            allocations = second_pairs(profile)
            if not allocations:
                continue
            for x in ([2] if t0==0 else ([3,4] if t0==1 else [3])):
                types=set()
                for counts in allocations:
                    zeta=(t0==0 and v0>1)
                    possible_extra=sum(t>0 and v==0 and t==r
                                       for (t,v),r in zip(rest,counts[1:]))
                    kind="split" if zeta else "both" if possible_extra else "smooth"
                    types.add(kind)
                    flag_table[x,kind] += 1
                assert len(types)==1
                configuration_table[x,types.pop()] += 1
                if x==2 and sum(t>0 and v==0 for t,v in rest)==3:
                    axis_table[v0>1]+=1
def rows(table):
    return tuple(tuple(table[x,k] for k in ("smooth","both","split")) for x in (2,3,4))
assert rows(configuration_table)==((2,8,8),(6,4,0),(2,4,0))
assert rows(flag_table)==((2,14,14),(6,6,0),(2,6,0))
assert axis_table=={True:2,False:2}
print("Secondary input conics verified: 10 forced integral, 8 split, 16 undecided by the flag counts.")
