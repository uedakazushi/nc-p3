"""Check intersection degrees and projected plane minors for the A4 corner model."""
from sympy import Matrix, expand, gcd_list, symbols

section, fibre = Matrix([1, 0]), Matrix([0, 1])
intersection = Matrix([[-2, 1], [1, 0]])

def degree(a, b):
    return (a.T * intersection * b)[0]

input_class = 2*section + 5*fibre
residual = input_class - section - 2*fibre
assert residual == section + 3*fibre
assert degree(residual, section) == degree(residual, fibre) == 1
d = symbols("d", integer=True)
assert expand(degree(input_class, section + d*fibre)) == 2*d + 1
equalities = []
for alpha in range(2):
    for centre in range(2):
        for simple in range(2):
            if centre + simple > 1:
                continue
            # m=3 forces 2d=2+alpha+centre+simple. For d=2 the section avoids T.
            twice_d = 2 + alpha + centre + simple
            if twice_d < 4 or twice_d % 2 or (twice_d == 4 and simple):
                continue
            equalities.append((twice_d//2, alpha, centre, simple))
assert equalities == [(2, 1, 1, 0)]

u, v, a, b, c, h = symbols("u v a b c h")
axis_minor = Matrix([[u**2*a, u**2*b], [u*c, u*h]]).det()
assert expand(axis_minor - u**3*(a*h-b*c)) == 0
assert [max(0, 3-(6-e)) for e in (3, 4, 5)] == [0, 1, 2]
# Test cancellation in a homogeneous coefficient matrix independently of realizability.
row2 = Matrix([v**2, 0, u**2])
row4 = Matrix([u**4 + v**4, u*v**3, u**4])
minors = row2.cross(row4)
assert gcd_list(list(minors)) == u and minors[0]/u == -u**2*v**3

# The same conductor-class identity applies when the two middle-root points are distinct.
T, M, ec, ej, ek = Matrix.eye(5).columnspace()
P5 = 2*T + 4*M - ec - ej - ek
assert 2*M + 2*T + 2*(M-ec) - P5 == ej + ek - ec
print("Verified the A4 plane residual, horizontal degree bound, plane determinant orders and conductor class.")
