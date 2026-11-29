"""Check restriction ranks on reduced and infinitesimal conductor fibers."""

from itertools import combinations_with_replacement
from sympy import Matrix, symbols, eye

# Sections of L on the normalized cubic scroll restrict to all pairs.
# The four descended coordinates restrict to multiples of the unit.
for relation in (0, 1):  # e^2=0 (double point), e^2=1 (split pair)
    sections = [(1, 0), (0, 0), (0, 0), (0, 0), (0, 1)]
    evaluations = []
    for i, j in combinations_with_replacement(range(5), 2):
        a, b = sections[i]
        c, d = sections[j]
        evaluations.append((i, j, Matrix([a*c+relation*b*d, a*d+b*c])))
    assert Matrix.hstack(*(v for _, _, v in evaluations)).rank() == 2
    assert Matrix.hstack(*(v for _, j, v in evaluations if j < 4)).rank() == 1

for e in (1, 3):
    assert sum(n+1 for n in (3+e, 3, 3-e)) == 12
assert (12-2) - (10-1) == 1
assert 3*4//2 == 6

# At a rank-one mark each entry of the adjugate has zero first jet.
t = symbols("t")
M = t*Matrix(4, 4, symbols("b:16")) + eye(4)[:, :1]*eye(4)[:1, :]
for i in range(4):
    for j in range(4):
        minor = M.minor_submatrix(i, j).det()
        assert minor.subs(t, 0) == minor.diff(t).subs(t, 0) == 0
print("PASS: split and double fibers, quadratic restriction ranks and cofactor vanishing order")
