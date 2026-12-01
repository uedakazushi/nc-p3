"""Plane classes, contracted components and budgets for the E6 cubic."""
from itertools import combinations, permutations


def pair(a,b):
    return a[0]*b[0]-sum(x*y for x,y in zip(a[1:],b[1:]))


def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))


h = (1,0,0,0,0,0,0)
exc = [(0,*[-int(i==j) for j in range(6)]) for i in range(6)]
P = (3,1,1,1,1,1,1)
F = sub(h,exc[0])
roots = [sub(a,b) for a,b in zip(exc,exc[1:])]+[(1,1,1,1,0,0,0)]
lines = exc+[(1,*[int(i in ij) for i in range(6)]) for ij in combinations(range(6),2)]
lines += [(2,*[int(i!=j) for j in range(6)]) for i in range(6)]
assert [l for l in lines if min(pair(l,r) for r in roots) >= 0] == [exc[-1]]
z = tuple(sum(m*x for m,x in zip((1,2,3,2,1,2),col)) for col in zip(*roots))
assert sub(P,z) == h and all(pair(z,r)<=0 for r in roots)
for J, degree, hits in [
    ((5,2,2,1,1,1,1),(1,3,5,7),(0,1,0,0,0,0)),
    ((6,2,2,2,2,2,1),(1,4,6,7),(0,0,0,0,1,0))]:
    assert tuple(pair(J,c) for c in (exc[-1],F,h,P)) == degree
    assert tuple(pair(J,r) for r in roots) == hits
assert pair(h,F)==1 and pair(P,F)==2 and pair(P,P)==3


def blowups(parent_graph, unspent, multiplicities, contracted_counts):
    # Strict exceptional intersection graph; every next point is fresh,
    # on one existing exceptional, or at an edge between two.
    if not multiplicities:
        unseen = {i for i,v in enumerate(unspent) if not v}
        count = 0
        while unseen:
            stack = [unseen.pop()]
            count += 1
            while stack:
                i = stack.pop()
                adjacent = unseen.intersection(parent_graph[i])
                unseen -= adjacent
                stack.extend(adjacent)
        contracted_counts.add(count)
        return
    m = multiplicities[0]
    n = len(unspent)
    choices = [()]+[(i,) for i in range(n)]
    choices += [(i,j) for i in range(n) for j in parent_graph[i] if i<j]
    for parents in choices:
        if any(unspent[i]<m for i in parents):
            continue
        graph = [s.copy() for s in parent_graph]+[set(parents)]
        remaining = unspent[:]+[m]
        for i in parents:
            remaining[i] -= m
            graph[i].difference_update(parents)
            graph[i].add(n)
        blowups(graph,remaining,multiplicities[1:],contracted_counts)


for mult in [(1,1,1,1,1),(2,1,1,1)]:
    counts = set()
    for order in set(permutations(mult)):
        blowups([],[],order,counts)
    assert counts == {0,1,2}
print("E6 plane classes, degree table and all feasible exceptional proximity graphs verified.")
assert pair(F,roots[0]) == pair(h,roots[-1]) == 1
assert pair(lines[5],roots[4]) == 1
