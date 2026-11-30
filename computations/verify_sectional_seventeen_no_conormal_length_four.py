"""Check the special-fiber elimination and the plane-exterior mark budgets."""
from sympy import symbols, expand, resultant

y, z, t, root, slope = symbols("y z t root slope")
# On the conductor plane use r2=1. A double line projecting isomorphically
# to each pencil has local equation (z-slope*y-root)^2, slope nonzero.
equation = (z-slope*y-root)**2
assert expand(resultant(z-t, equation, z) - (t-slope*y-root)**2) == 0
available = 20-7-3
upper_bounds = {"finite": 2**3, "one marked line": 3+4, "two marked lines": 2*3+2}
assert all(bound < available for bound in upper_bounds.values())
print("Doubled conductor specialization and exterior-mark contradiction verified.")
