"""Enumerate ADE roots and the integral marked exceptional cycles with degree budget four."""
from sympy import Matrix, eye


def diagram(family, rank):
    if family == "A":
        return [(i,i+1) for i in range(rank-1)]
    if family == "D":
        return [(i,i+1) for i in range(rank-2)] + [(rank-3,rank-1)]
    return [(i,i+1) for i in range(rank-2)] + [(2,rank-1)]


def positive_root_bounds(cartan):
    rank = cartan.rows
    simple = [tuple(int(i == j) for i in range(rank)) for j in range(rank)]
    seen, stack = set(simple), list(simple)
    columns = [[(j,int(cartan[j,i])) for j in range(rank) if cartan[j,i]]
               for i in range(rank)]
    while stack:
        root = stack.pop()
        for i, column in enumerate(columns):
            pairing = sum(root[j]*a for j,a in column)
            if not pairing:
                continue
            reflected = list(root)
            reflected[i] -= pairing
            candidate = tuple(reflected)
            if candidate not in seen:
                seen.add(candidate)
                stack.append(candidate)
    return [max(root[i] for root in seen) for i in range(rank)]


found = set()
for family, ranks in [("A",range(1,9)),("D",range(4,9)),("E",range(6,9))]:
    for rank in ranks:
        edges = diagram(family,rank)
        cartan = 2*eye(rank)
        for i,j in edges:
            cartan[i,j] = cartan[j,i] = -1
        bounds = positive_root_bounds(cartan)
        for i,bound in enumerate(bounds):
            cycle = 2*cartan.inv()[:,i]
            degrees = [sum(j in edge and i not in edge for edge in edges) for j in range(rank)]
            if bound != 1 or any(not v.is_Integer for v in cycle) or max(degrees)>2 or cycle[i]>4:
                continue
            assert (cycle.T*cartan*cycle)[0] == 2*cycle[i]
            found.add((family,rank,i,int(cycle[i])))
expected = {("A",2*m-1,m-1,m) for m in range(1,5)}
expected |= {("D",4,i,2) for i in [0,2,3]}
expected |= {("D",2*m,i,m) for m in [3,4] for i in [2*m-2,2*m-1]}
assert found == expected, found ^ expected
print("PASS: all ADE diagrams through rank eight, root bounds and weighted A/D list",len(found))
