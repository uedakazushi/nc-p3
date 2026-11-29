"""Check the dual conic covers and the genus-three two-torsion permutation model."""
from sympy import discriminant, expand, symbols

# For a conic tangent parametrization from the affine parabola, intersect its
# tangent y=2tx-t^2 with the line y=b*x through the shared point at the origin.
t,z,b,c = symbols("t z b c")
equation = t*t-2*z*t+b*z
assert expand(discriminant(equation,t)-4*z*(z-b)) == 0
assert expand(discriminant(equation.subs(b,c),t)-4*z*(z-c)) == 0
assert expand(equation.subs(b,0)-t*(t-2*z)) == 0
assert all(2*k+3-(k+2)>0 for k in range(9))

full = (1<<8)-1
classes = {min(s,full^s) for s in range(full+1) if s.bit_count()%2 == 0}
assert len(classes) == 64
# With a four-four partition the ordered unequal pairs split into two nonempty sets.
block = set(range(4))
same = sum((a in block)==(b in block) for a in range(8) for b in range(8) if a!=b)
assert same == 24 and 8*7-same == 32
print("PASS: two distinct tangency square classes, tangent-line degeneration and 64 torsion classes")
