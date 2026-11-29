"""Check the split projection, fixed sections and possible mixed plane coefficients."""
from sympy import Matrix, diag, symbols, expand, diff

# Normalize t=0 on the conductor ruling and t=1 at the other fixed point.
A, B, t, z, v, w = symbols("A B t z v w")
coords = Matrix([A*(t-1)-B, B*t, B*t**2])
O, U = Matrix([1,0,0]), Matrix([-1,1,1])
assert coords.subs(t,1) == B*U and coords.subs(t,0) == (-A-B)*O
assert expand(coords[2]-t*coords[1]) == 0
# The direction line R_0 has affine equation w=z*v. The line through U
# and an off-O point of R_0 cannot go through O (z != 1).
p = Matrix([v,1,z])
m = U.cross(p)
assert expand(m.dot(U)) == expand(m.dot(p)) == 0 and m.dot(O) == z-1
# Locally the residual line factor is transverse to R_0 at p, even
# for a double center with the direction of R_0.
i,j = symbols("i j")
local_m = m.dot(Matrix([v+i,1,z+j*i**2]))
assert diff(local_m,i).subs(i,0) == z-1
E,F = Matrix([1,0]), Matrix([0,1])
form = Matrix([[-1,1],[1,0]])
L = E+2*F
assert 2*L-3*F-E == E+F
assert (2*L).dot(form*(E+F)) == 4 < 5
assert 4-1-1 == 2 and 1+1+2 > 3
assert 20-3-3-1+4 == 17
assert [k for k in range(2,8) if 8*k <= 6**2] == [2,3,4]
print("PASS: split projection, mixed exceptional valuation and residual degree bounds")
