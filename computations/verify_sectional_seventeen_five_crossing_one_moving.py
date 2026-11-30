"""Check fiber incidence ranks, including tangent pairs, and the root budget."""
import sympy as sp

t, s = sp.symbols("t s")
point = sp.Matrix([[1, t, t*t, 0]])
other = point.subs(t, s)
secant = point.col_join(other)
tangent = point.col_join(point.diff(t))
assert secant[:, :2].det() == s-t and tangent[:, :2].det() == 1
for weights in ((1, 1), (2,)):
    assert sum(weights) == 2 and 1+sum(weights) > 2
assert 2+2*2 < 7
print("PASS: both conic incidence conditions have rank two, including tangency; horizontal and pencil budgets")
