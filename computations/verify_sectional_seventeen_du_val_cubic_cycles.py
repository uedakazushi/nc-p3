"""Numerical chambers and exceptional genus increments on normal cubic kernels."""
from itertools import combinations, combinations_with_replacement


def unload(initial, edges, reverse=False):
    intersections = list(initial)
    defect = 0
    coefficients = [0]*len(initial)
    while max(intersections) > 0:
        choices = [i for i, value in enumerate(intersections) if value > 0]
        i = choices[-1] if reverse else choices[0]
        defect += intersections[i]-1
        coefficients[i] += 1
        intersections[i] -= 2
        for a, b in edges:
            if i == a:
                intersections[b] += 1
            if i == b:
                intersections[a] += 1
    return coefficients, defect


edges = [(0, 1), (1, 2), (2, 3), (3, 4), (2, 5)]
rows = []
for degree in range(3, 8):
    for ascending in combinations_with_replacement(range(degree+1), 6):
        m = ascending[::-1]
        square = degree**2-sum(i*i for i in m)
        if sum(m[:3]) > degree or 3*degree-sum(m) != 7 or square not in (9, 11, 13, 15):
            continue
        genus = 1+(square-7)//2
        root_orders = {abs(a-b) for a, b in combinations(m, 2)}
        root_orders.update(abs(degree-sum(t)) for t in combinations(m, 3))
        root_orders.add(abs(2*degree-sum(m)))
        node = [(n, genus+n*n//4) for n in sorted(root_orders) if genus+n*n//4 in (4, 5)]
        for n in root_orders:
            assert unload([n], [])[1] == n*n//4
        initial = [m[i]-m[i+1] for i in range(5)]+[degree-sum(m[:3])]
        cycle, jump = unload(initial, edges)
        assert unload(initial, edges, reverse=True) == (cycle, jump)
        assert genus+jump == 5
        rows.append((degree, m, node, jump))
assert rows == [(4, (2,1,1,1,0,0), [(3,4)], 3),
                (4, (1,1,1,1,1,0), [(2,4),(3,5)], 2),
                (5, (3,1,1,1,1,1), [(2,4)], 2),
                (5, (2,2,1,1,1,1), [(0,4),(1,4),(2,5)], 1),
                (6, (2,2,2,2,2,1), [(0,5),(1,5)], 0)]
print("Verified five Weyl chamber rows, all single-node intersections and both E6 unloading orders.")
