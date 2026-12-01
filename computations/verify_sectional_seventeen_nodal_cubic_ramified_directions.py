"""Verify adjunction on the two conductor sections and the projective branch equation."""
from sympy import Matrix, diag, symbols

# G, then six total exceptional classes in the order used in the proof.
G, e1, e2, e3, a1, a2, es = [Matrix.eye(7).col(i) for i in range(7)]
metric = diag(2, -1, -1, -1, -1, -1, -1)
def intersection(x, y):
    return (x.T * metric * y)[0]

canonical = -2*G + e1 + e2 + e3 + a1 + a2 + es
kernel = 2*G-e1-e2-e3-a1-a2
h = 3*G-2*e1-2*e2-e3-es
sections = [e1-a1, e2-a2]
residual = (e3-es)+2*a1+2*a2
assert canonical + sum(sections, Matrix.zeros(7, 1)) - 2*kernel + 2*h == residual
for i, section in enumerate(sections):
    assert [intersection(x, section) for x in [e3-es, a1, a2]] == [0, int(i == 0), int(i == 1)]
    assert intersection(h, section) == 2 and intersection(kernel, section) == 0
assert all(intersection(h, x) == 0 for x in [e3-es, a1, a2])

A, B, C, z = symbols("A B C z")
# Affine pencil basis on A != 0, followed by a homogeneous infinity check.
p, q = A*z-B, A*z**2-C
assert (p*q.diff(z)-q*p.diff(z)-A*(A*z**2-2*B*z+C)).expand() == 0
u, v = symbols("u v")
eq = A*v**2-2*B*u*v+C*u**2
assert eq.subs({u: 0, v: 1}) == A
for (a, b, c), roots in [((3, 1, 7), [97, 371]), ((5, 6, 1), [518, 606])]:
    assert [t for t in range(701) if (a*t*t-2*b*t+c) % 701 == 0] == roots
print("Residual divisor, both restrictions, Wronskian and four modular directions verified.")
