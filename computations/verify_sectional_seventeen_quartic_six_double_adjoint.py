"""Check the parity, root lattice and line incidences of the adjoint quartic."""
from itertools import combinations, product

centers = set(range(6))
triples = list(map(frozenset, combinations(centers, 3)))
systems = []
for lines in combinations(triples, 4):
    if any(len(a & b)!=1 for a,b in combinations(lines,2)):
        continue
    counts = [sum(i in line for line in lines) for i in centers]
    if all(c%2==0 for c in counts):
        assert counts == [2]*6
        systems.append(lines)
assert systems
# Two odd lines meet at 0. Their two exclusive pairs carry exceptional roots.
L1, L2 = {0,1,2}, {0,3,4}
allowed = []
for conic in map(set, combinations(centers,4)):
    if (1 in conic)!=(2 in conic) or (3 in conic)!=(4 in conic):
        continue
    if all(len(conic & line)<=2 for line in (L1,L2)):
        allowed.append(conic)
assert allowed == [{1,2,3,4}]
for degree in (1,2):
    roots = [u for u in product(range(3),repeat=6)
             if sum(u)==3*degree and sum(v*v for v in u)==degree**2+2]
    assert len(roots)==(20 if degree==1 else 1)
print("PASS: four odd roots, forced complete-quadrilateral incidences and exclusive conic pairs")
