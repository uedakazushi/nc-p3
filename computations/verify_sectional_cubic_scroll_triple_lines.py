"""Enumerate the horizontal section degrees and check the pencil incidence."""
from sympy import Matrix, symbols

# d=2(b+1)-e, e<=3, d<=3 imply b<=2.
cases = {(d, b, e) for d in (1, 3) for b in range(3) for e in range(4)
         if d == 2 * (b + 1) - e}
assert cases == {(1, 0, 1), (1, 1, 3), (3, 1, 1), (3, 2, 3)}
assert all(p == 2 and r == 1 for p in range(3) for r in range(2) if p + r >= 3)
assert (8 - 3) % 2 == 1
# Axis spanned by e0,e1. A different incident line, in adapted coordinates,
# is spanned by e0,e2. Its intersection with the generic pencil plane is e0.
s, t = symbols("s t")
incident_line = Matrix.eye(4)[:, [0, 2]]
restriction = Matrix([[0, 0, s, t]]) * incident_line
assert restriction.nullspace() == [Matrix([1, 0])]
print("PASS: horizontal section degrees, residual length bound, and kernel pencil incidence")
