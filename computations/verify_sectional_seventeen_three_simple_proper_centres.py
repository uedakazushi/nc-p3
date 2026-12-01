"""Verify the root inventory and curve-class arithmetic for five common points in an arc."""
from itertools import combinations,product

def pairing(v,w):
    return v[0]*w[0]-sum(a*b for a,b in zip(v[1:],w[1:]))

h=(1,0,0,0,0,0,0)
j=(4,-1,-1,-1,-1,-1,0)
p=(3,-1,-1,-1,-1,-1,-1)
conic=(2,-1,-1,-1,-1,-1,-1)
assert pairing(j,conic)==3
for i,k in combinations(range(1,6),2):
    line=tuple(1 if n==0 else -int(n in (i,k,6)) for n in range(7))
    assert pairing(line,line)==-2 and pairing(line,p)==0 and pairing(line,j)==2
    assert pairing(line,conic)==-1
    prior=tuple(1 if n==i else -1 if n==6 else 0 for n in range(7))
    assert pairing(prior,prior)==-2 and pairing(prior,p)==0
    assert pairing(prior,j)==1 and pairing(prior,line)==pairing(prior,conic)==0
for n in (1,2):
    for mult in product(range(n+1),repeat=6):
        if sum(mult)==3*n and sum(v*v for v in mult)==n*n+2:
            assert all(v in (0,1) for v in mult)
# Divisor classes on C have coordinates in (K,A,T).
old=(3,-1,0)
given=(4,-1,-1)
canonical=(1,0,0)
def diff(a,b):
    return tuple(x-y for x,y in zip(a,b))
delta=diff(diff(tuple(2*x for x in old),given),canonical)
assert delta==(1,-1,1) and diff((2,-1,0),delta)==(1,0,-1)
print("Five-arc roots, transverse-branch degrees, and conductor divisor arithmetic verified.")

# Enumerate all collections of root lines allowed by nonnegative intersection.

def line_class(triple):
    return (1,)+tuple(-int(i in triple) for i in range(1,7))

def systems(lines,chosen=()):
    yield chosen
    for i,root in enumerate(lines):
        if all(pairing(root,old)>=0 for old in chosen):
            yield from systems(lines[i+1:],(*chosen,root))

def components(roots):
    todo=set(roots)
    while todo:
        group={todo.pop()}
        while True:
            nodes={r for r in todo if any(pairing(r,t)>0 for t in group)}
            if not nodes:
                break
            group |= nodes
            todo -= nodes
        yield group

ordinary=[line_class(t) for t in combinations(range(1,6),3)]
all_proper=[line_class(t) for t in combinations(range(1,7),3)]
above_line=[line_class((1,i,6)) for i in range(2,6)]
above_root=(0,1,0,0,0,0,-1)
target={line_class((i,k,6)) for i,k in combinations(range(1,6),2)}
target.add(conic)
for proper in (False,True):
    choices=all_proper if proper else ordinary+above_line
    for candidate in systems(choices):
        roots=candidate if proper else (above_root,*candidate)
        if any(pairing(r,t)<0 for r,t in combinations(roots,2)):
            continue
        for component in components(roots):
            assert len(component)<=3
            cycle=tuple(sum(t) for t in zip(*component))
            assert pairing(cycle,cycle)==-2
            if pairing(j,cycle)>1:
                assert cycle in target
print("Every old connected root configuration is A1, A2 or A3, with the required restricted cycle.")
