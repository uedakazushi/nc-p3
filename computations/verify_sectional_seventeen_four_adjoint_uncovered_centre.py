"""Enumerate the no-three-collinear all-exterior centre budgets."""
from itertools import combinations, product
vertices = set(range(4))
edges = list(combinations(vertices,2))
for n in range(2,7):
    for graph in combinations(edges,n):
        covered=set().union(*map(set,graph))
        if covered!=vertices:
            assert len(covered)==3 and n in (2,3)
            if n==2:
                assert len(set(graph[0])&set(graph[1]))==1
profiles=[(u,(3+1+sum(u))//2) for u in product((0,1),repeat=3) if sum(u)%2==0]
pairs={(m,n) for u,m in profiles for v,n in profiles if all(a+b<=1 for a,b in zip(u,v))}
assert pairs=={(2,2),(2,3),(3,2)}
assert 3+1>max(n for _,n in pairs)
print("Uncovered-vertex incidence types, shared simple D and the planar intersection bound verified.")
