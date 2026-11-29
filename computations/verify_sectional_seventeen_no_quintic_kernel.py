"""Verify the cone restriction, residual root, and mark bounds with multiplicities."""
from sympy import Matrix, expand, symbols

u, w, z, n0, n1, n2, nv, a, b0, b1, b2 = symbols("u w z n0 n1 n2 nv a b0 b1 b2")
b = b0 + b1*u + b2*u**2
point = Matrix([w, w*u, w*u**2, z])
chord = Matrix([n0, n1, n2, nv])
plane = b*chord + a*Matrix([b0, b1, b2, 0])
moving = n0 + n1*u + n2*u**2 + a
assert expand(plane.dot(point)-b*(w*moving+z*nv)) == 0
assert expand((w*moving+z*nv).subs({w:nv, z:-moving}, simultaneous=True)) == 0
for common_degree in range(3):
    for distinct_lines in range(common_degree+1):
        for saturated in range(distinct_lines+1):
            remaining = 2*(4-common_degree)-saturated
            on_lines = 2*distinct_lines+saturated
            assert remaining + on_lines <= 8
assert 4*2 < 20-7-3-1
print("PASS: cone factorization, moving section and all fixed-generator mark bounds")
