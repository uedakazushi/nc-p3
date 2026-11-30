"""Check the smooth conic jet and intersection budgets for all center choices."""
from itertools import combinations

h = (0, 2, 2, 2, 1, 1, 1, 1, 1)
p = (0, 2, 2, 1, 1, 1, 1, 0, 0)
degrees = set()
for u, v in combinations(range(4, 9), 2):
    base = {3, u, v}
    others = sorted(set(range(1, 9)) - base)
    for n in range(len(others)+1):
        for extra in combinations(others, n):
            centers = base.union(extra)
            degree = 10 - sum(h[i] for i in centers)
            kernel = 8 - sum(p[i] for i in centers)
            s = len({1, 2} & centers)
            b = len({7, 8} & centers)
            assert kernel == degree - 1 + b
            if degree >= 0 and 3 <= 6-degree-s and kernel-2 >= 2*(2-s):
                degrees.add(degree)
                assert degree != 1 or s == b == 2
assert degrees == {1}
for m in (2, 3):
    for k in range(m):
        annihilator = [j for j in range(m) if j+k >= m]
        assert annihilator == list(range(m-k, m)) and 0 not in annihilator
print("PASS: exceptional jet deficits and all smooth-conic degree bounds")
