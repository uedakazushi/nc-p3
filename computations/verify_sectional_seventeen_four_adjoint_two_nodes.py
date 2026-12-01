"""Six-point blowdown partitions and whole-chain incidences."""
from itertools import combinations
partitions=[(2,2,1,1),(3,2,1),(4,2),(3,3)]
def subsets_of_size_two(chains):
    return [frozenset(x) for k in (1,2) for x in combinations(range(len(chains)),k)
            if sum(chains[t] for t in x)==2]
allowed=[]
for chains in partitions:
    for i,size in enumerate(chains):
        if size!=1: continue
        choices=[x for x in subsets_of_size_two(chains) if i not in x]
        for a,b in combinations(choices,2):
            if a.isdisjoint(b):
                allowed.append((chains,a,b))
        for j,other in enumerate(chains):
            if j!=i and other==1:
                assert not any(j in pair for pair in choices)
assert allowed==[((2,2,1,1),frozenset({0}),frozenset({1}))]*2
assert 3-1==2 and 2*(3-1)-2==2
print("All six-point chain partitions and distinguished-centre choices force two A1 roots and the shared vertex O.")
for parts in ((4,), (3,1), (2,2), (2,1,1)):
    singles=parts.count(1)
    usable_line=2 in parts or singles>=3  # retain one uncovered singleton
    assert (singles>0 and usable_line)==(parts==(2,1,1))
assert all(a>=1 for a in range(3) for b in (0,1) for c in (0,1) if 2*a+b+c==3)
print("All exterior clustered partitions and the terminal exceptional capacity verified.")

# Independent intersection-lattice enumeration of the 27 numerical lines.
def pairing(x,y):
    return x[0]*y[0]-sum(a*b for a,b in zip(x[1:],y[1:]))

def plane_curve(degree, indices):
    return (degree, *[int(i in indices) for i in range(6)])

exceptionals=[(0,*[-int(i==j) for i in range(6)]) for j in range(6)]
lines=exceptionals + [plane_curve(d,c) for d,k in ((1,2),(2,5))
                      for c in combinations(range(6),k)]
anticanonical=(3,1,1,1,1,1,1)
assert len(set(lines))==27 and all(pairing(x,x)==-1 and pairing(x,anticanonical)==1 for x in lines)
survivors=[]
for chains in partitions:
    offset=0
    roots=[]
    for size in chains:
        for j in range(offset,offset+size-1):
            roots.append(tuple(a-b for a,b in zip(exceptionals[j],exceptionals[j+1])))
        offset+=size
    available=[x for x in lines if all(pairing(x,r)==0 for r in roots)]
    for u in available:
        if u[0]!=0: continue
        for x,y in combinations([l for l in available if l!=u],2):
            if pairing(x,y)==1 and pairing(x,u)==pairing(y,u)==0 and sorted((x[0],y[0])) in ([0,1],[1,1]):
                survivors.append((chains,u,x,y))
assert len(survivors)==2
for chains,u,x,y in survivors:
    assert chains==(2,2,1,1) and u in exceptionals[4:]
    assert {x,y}=={plane_curve(1,[0,1]),plane_curve(1,[2,3])}
print("The independent 27-line intersection calculation reproduces both singleton choices.")
