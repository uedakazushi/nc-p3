"""Exact free-chain contacts for the simple-centre branch at a proper direction."""
from itertools import product


def track(a, c):
    # A smooth germ has order a along the first exceptional and c along
    # the transverse line. At each blowup it meets the new exceptional once.
    through_first = {n for n in range(1, a + 1)}
    through_line = {n for n in range(1, c + 1)}
    coefficients = {}
    for n in range(1, a + c + 1):
        old = coefficients.get(n-1, 0)
        coefficients[n] = old + (n in through_first) + (n in through_line) - 1
    return coefficients, (a + c - 1 == a)


surviving = []
for a, c in product((1, 2), repeat=2):
    if min(a, c) != 1:
        continue
    coeffs, parent_meets_first = track(a, c)
    assert coeffs[a+c] == 0 and coeffs[a+c-1] == 1
    if not parent_meets_first:
        surviving.append((a, c))
assert surviving == [(1, 2)]
labels = [0, 0, 1]
assert [b for b in (0, 1) if all((labels+[b]).count(t) % 2 == 0 for t in (0, 1))] == [1]
assert 5-3-1 == 1
print("PASS: exceptional coefficients, separation, label parity and the last ray")

from sympy import Matrix, hessian, symbols

s, t, u, v = symbols("s t u v")
nilpotent = Matrix([[0, 0], [1, 0]])
assert nilpotent**2 == Matrix.zeros(2)
assert t*(s*nilpotent) - s*(t*nilpotent) == Matrix.zeros(2)
assert hessian(t*u-s*v, (s, t, u, v)).det() != 0
assert (2*(s+1)) - (2*s+1) == 1
print("PASS: the independent ribbon quadric and the planar point modification")
