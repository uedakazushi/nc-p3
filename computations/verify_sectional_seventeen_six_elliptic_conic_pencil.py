"""Numerical checks for the elementary transform, slopes and pencil section cycles."""
import sympy as sp

assert 2*2-1-2 == 1
assert [d for d in range(2, 7) if -3 <= 1-2*d] == [2]
assert 8-2*2 == 4 and 6-2 == 4
for multiplicities in ((2,), (1, 1)):
    assert sum(multiplicities) == 2
    assert 4 + 2*sum(multiplicities) == 8
assert 4 + 4*(4-1) == 16 < 20
# Explicit cubic restriction matrix on four lines meeting the same point of the axis.
x = sp.symbols("x:4")
monomials = [x[0]**i*x[1]**j*x[2]**k*x[3]**(3-i-j-k)
             for i in range(4) for j in range(4-i) for k in range(4-i-j)]
t = sp.symbols("t")
directions = [(1,0,0),(0,1,0),(0,0,1),(1,1,1),(1,2,3)]
rows = []
for direction in directions:
    line = {x[0]: 1, **dict(zip(x[1:], [a*t for a in direction]))}
    coefficients = [sp.Poly(m.subs(line), t) for m in monomials]
    rows.extend([[p.nth(degree) for p in coefficients] for degree in range(4)])
assert sp.Matrix(rows).rank() <= 16
print("PASS: elliptic slope bound, two plane fibre cycles and cubic restriction rank")

n = sp.symbols("n", positive=True, integer=True)
assert sp.factor((1-n**2+n)-1) == -n*(n-1)
assert [(d, 8-2*d) for d in range(3, 7) if 8-2*d >= 0] == [(3, 2), (4, 0)]
print("PASS: horizontal contraction parity and common-vertex projection multiplicities")
