"""Intersection and mark budgets for a contracted end with a separate nodal fibre."""
from itertools import product
from sympy import Matrix

gram = Matrix.diag(-1, 0, -1, -1, -1, -1, -1, -1)
gram[0, 1] = gram[1, 0] = 1
T, f, e1, e2, V, s, a, b = [Matrix.eye(8).col(i) for i in range(8)]


def pair(left, right):
    return left.dot(gram * right)


P5 = 2*T + 3*f - e1-e2-V
H = P5+f-s
P = P5-a-b
E = f-e1-e2
G = f-V
assert pair(H, H) == 8
for fibre, degrees in [
    ([E, e1, e2], [0, 1, 1]),
    ([E, e1-e2, e2, e2], [0, 0, 1, 1]),
    ([G-s, V-s, s, s], [0, 0, 1, 1])
]:
    assert sum(fibre, f*0) == f
    assert [pair(H, curve) for curve in fibre] == degrees
profiles = set()
for first, second, third in product(range(2), repeat=3):
    if first+second > 1:
        continue
    section = T+f-first*e1-second*e2-third*V
    m = pair(H, section)
    assert m == 4-first-second-third and pair(P, section) == m-1
    if m <= 3:
        profiles.add((m, first+second, third))
assert profiles == {(3, 1, 0), (3, 0, 1), (2, 1, 1)}
assert max(3+3+9+2, 3+12+2, 8+3+6+2) < 20
assert 20-3-3-2 > 10 and 20-3-2 > 16-3
print("Separate nodal fibre: both alpha configurations, section degrees and mark deficits verified.")
