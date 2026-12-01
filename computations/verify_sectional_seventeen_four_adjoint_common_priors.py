"""Check the degree arithmetic for two prior curves over the same axis vertex."""
from itertools import product

# In the connected case, the contracted line through the centres uses half
# the intersection budget of each prior (-2)-curve in a general plane.
possible = []
for a, b in product(range(2), repeat=2):
    for degree in range(7):
        old_double = (degree - b) // 2
        if 2 * degree - a - b == 3 and degree == 2*old_double + b:
            possible.append((a, b, degree, degree + old_double - a))
assert possible == [(1, 0, 2, 2)]

# Even A1 branch, r=sR and z=sZ in the nontrivial blowup chart. The tangent
# form rs*v+z*(a*r+b*s+c*z) cannot be nondegenerate when v=0.
import sympy as sp

r, s, z, v, a, b, c = sp.symbols('r s z v a b c')
quadric = r*s*v + z*(a*r + b*s + c*z)
hessian_det = sp.factor(sp.hessian(quadric, (r, s, z)).det())
assert sp.expand(hessian_det - 2*v*(a*b-c*v)) == 0

# Signed total-exceptional coefficients of the full Cartier preimage.
for degree, expected in [(1, -1), (3, 1)]:
    a_coeff = degree-2
    assert a_coeff == expected and 2*degree-2*a_coeff-1 == 3
# A second axis must use three positive degrees of the special member.
for uses_direction in (0, 1):
    allocations = [(m, t) for m in range(2) for t in range(2+uses_direction)
                   if m*(4-uses_direction) + t == 3]
    if uses_direction:
        assert allocations == [(1, 0)] and 1-uses_direction == 0
    else:
        assert allocations == []
print('Verified centre degrees, the A1 tangent determinant, and all plane-pencil allocations.')
