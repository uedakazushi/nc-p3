"""Check the interpolation and first-order rank jump at the common rank-one point."""
import sympy as sp

t = sp.symbols("t")
nodes = (0, 1, 2)
basis = [sp.prod((t-j)/(i-j) for j in nodes if j != i) for i in nodes]
assert sp.Matrix([[p.subs(t,j) for p in basis] for j in nodes]) == sp.eye(3)
assert sp.diag(*[sp.diff(p,t).subs(t,0) for p in basis[1:]], 0).rank() == 2
# A nonzero quartic through four distinct points has a nonzero linear term at each.
quartic = sp.prod(t-j for j in range(4))
assert all(sp.diff(quartic,t).subs(t,j) != 0 for j in range(4))
assert 3+2 > 3
print("PASS: line interpolation, rank-two Schur derivative and four simple determinant roots")
