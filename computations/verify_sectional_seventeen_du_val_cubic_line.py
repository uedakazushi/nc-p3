"""Exceptional correction costs for a strict line through a Du Val cubic point."""
from itertools import combinations


def cycle(graph, seed, contacts):
    a = seed[:]
    while True:
        hits = [contacts[i]-2*a[i]+sum(a[j] for j in adj) for i, adj in enumerate(graph)]
        if max(hits) <= 0:
            return a
        a[hits.index(max(hits))] += 1


def check(n, edges, expected):
    graph = [set() for _ in range(n)]
    for i, j in edges:
        graph[i].add(j)
        graph[j].add(i)
    fundamental = cycle(graph, [1]*n, [0]*n)
    result = {}
    for i in range(n):
        if fundamental[i] != 1:
            continue
        U = cycle(graph, [0]*n, [int(i==j) for j in range(n)])
        square = -2*sum(x*x for x in U)+2*sum(U[a]*U[b] for a,b in edges)
        assert square == -2*U[i]
        result[i] = U[i]
    assert result == expected


for n in range(1, 7):
    check(n, [(i,i+1) for i in range(n-1)],
          {i:min(i+1,n-i) for i in range(n)})
for n in range(4, 7):
    check(n, [(i,i+1) for i in range(n-3)]+[(n-3,n-2),(n-3,n-1)],
          {0:2,n-2:n//2,n-1:n//2})
check(6, [(0,1),(1,2),(2,3),(3,4),(2,5)], {0:2,4:2})


def pair(a,b):
    return a[0]*b[0]-sum(x*y for x,y in zip(a[1:],b[1:]))


lines = [(0,*[-int(i == j) for j in range(6)]) for i in range(6)]
lines += [(1,*[int(i in ij) for i in range(6)]) for ij in combinations(range(6),2)]
lines += [(2,*[int(i != j) for j in range(6)]) for i in range(6)]
assert {1+pair(a,b) for a in lines for b in lines} == {0,1,2}
print("All rank-at-most-six ADE line costs and 729 pairs of line classes verified.")
