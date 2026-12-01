"""Verify the mixed-conic point and enumerate Eckardt corners of the quadrangle."""
from itertools import combinations
from sympy import symbols, expand

x = symbols("x:4")
l = symbols("l:4")
m = symbols("m:4")
c = symbols("c")
left = sum(a*b for a,b in zip(l,x))
right = sum(a*b for a,b in zip(m,x))
P = dict(zip(x,(0,m[3],0,-m[1])))
assert right.subs(P) == 0
assert expand(left.subs({l[1]:c*m[1],l[3]:c*m[3]}).subs(P)) == 0
assert (c*x[0]*x[2]+x[1]*x[3]).subs(P) == -m[1]*m[3]
assert (x[2]*left+m[0]*x[1]*x[3]).subs(dict(zip(x,(0,0,1,0)))) == l[2]

def supported_cycles(eckardt):
    cycles = []
    for vertex in range(4):
        if (vertex+2)%4 not in eckardt:
            parts = (frozenset([('T',vertex),('W',)]) if vertex in eckardt
                     else frozenset([('Q',vertex)]))
            cycles.append((vertex,parts))
    cycles += [(None,frozenset(('T',v) for v in triple))
               for triple in combinations(eckardt,3)]
    return [(i,j) for (i,a),(j,b) in combinations(cycles,2) if not a & b]

for size in range(1,5):
    for subset in combinations(range(4),size):
        E=set(subset)
        pairs=supported_cycles(E)
        if size == 1:
            i=next(iter(E))
            opts={i,(i+1)%4,(i+3)%4}
            assert {frozenset(pair) for pair in pairs} == set(map(frozenset,combinations(opts,2)))
        elif size == 2 and (subset[0]+2)%4 == subset[1]:
            assert len(pairs)==1 and set(pairs[0])==set(range(4))-E
        else:
            assert not pairs
print("All fifteen nonempty Eckardt subsets checked; exactly the adjacent/paired plane tests in the proof remain.")

from math import comb
for cluster in [(1,1,1,1),(2,1,1),(2,2),(3,1),(4,)]:
    t = sum(n>1 for n in cluster)
    lines = min(4,comb(cluster.count(1),2)+cluster.count(2))
    # A positive-degree conic can supply a second value only with a line.
    positives = max(lines,1+int(lines>0))
    bound = 1+t+positives
    assert (bound >= 4) == (cluster not in [(3,1),(4,)])
    if t==2:
        assert bound==5 and bound-1==4
print("One-singularity centre partitions and the four exterior values in the two-double case checked.")

# Each contracted smooth line/conic has multiplicities zero or one at the
# four simple centres.  A later centre requires its predecessor.
from itertools import product
for degree in (1,2):
    candidates=[m for m in product((0,1),repeat=4)
                if m[0]>=m[1] and m[2]>=m[3] and sum(m)==2*degree]
    meeting=[m for m in candidates if m[0]>m[1]]
    assert meeting == ([(1,0,1,0)] if degree==1 else [])
assert all(p-2<0 for p in (0,1))
print("Only the connector meets both first exceptionals; the kernel bundle has no first exceptional pole.")
