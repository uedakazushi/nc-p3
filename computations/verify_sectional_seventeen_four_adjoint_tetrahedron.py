"""Enumerate the centre graphs, plane budgets and skew-line Segre restrictions."""
from itertools import combinations, product
from sympy import Matrix, symbols

vertices = range(4)
edges = list(combinations(vertices, 2))
types = set()
for count in (3, 4):
    for graph in combinations(edges, count):
        degrees = sorted(sum(i in edge for edge in graph) for i in vertices)
        if max(degrees) <= 2:
            types.add(tuple(degrees))
            assert all(any(v not in edge for edge in graph) for v in vertices)
assert types == {(0, 2, 2, 2), (1, 1, 2, 2), (2, 2, 2, 2)}
for o, a, b, c in product(range(4), repeat=4):
    n = 3*o + a+b+c
    if n+2*o == 3:
        assert (o, n) == (0, 3)
profiles = [(u, (3+sum(u))//2) for u in product((0, 1), repeat=4) if sum(u)%2]
pairs = [(n,m) for u,n in profiles for v,m in profiles if all(a+b<=1 for a,b in zip(u,v))]
assert set(pairs) == {(2,2),(2,3),(3,2)}
assert [(n,n-(3*n//2-3)) for n in (2,4,6)] == [(2,2),(4,1),(6,0)]
# After choosing coordinates on two skew lines a third skew line is a graph.
t = symbols("t")
restrictions = [1,t,t,t**2]
assert Matrix([[p.expand().coeff(t,j) for p in map(lambda q:q+t*0, restrictions)] for j in range(3)]).rank()==3
print("Tetrahedron graph types, triangle projection defects, disjoint centre profiles and Segre graph rank verified.")
