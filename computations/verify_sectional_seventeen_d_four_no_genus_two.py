"""Check the D4 conic-bundle classes, the conjugate residue and fibre constraints."""
from sympy import Matrix, diff, simplify, symbols

# Basis: negative section, fibre, total exceptionals 1,2,3,s,a,b.
gram = Matrix.diag(-1, 0, -1, -1, -1, -1, -1, -1)
gram[0, 1] = gram[1, 0] = 1
T, f, e1, e2, e3, s, a, b = [Matrix.eye(8).col(i) for i in range(8)]


def pair(left, right):
    return left.dot(gram * right)


P5 = 2*T + 3*f - e1 - e2 - e3
H = P5 + f - s
P = P5 - a - b
K = -P5 + s + a + b
E, D, F, V = f-e1-e2, e1-e3, e2, e3
leaf = T - a
roots = [E, D, F-b, leaf]
assert [[pair(x, y) for y in roots] for x in roots] == [
    [-2, 1, 1, 1], [1, -2, 0, 0], [1, 0, -2, 0], [1, 0, 0, -2]
]
assert [pair(P, x) for x in roots] == [0]*4
assert [pair(H, x) for x in roots] == [0, 0, 1, 2]
assert 2*f + 2*T - P5 == V-E
assert K + 2*leaf - 2*(P-H) == V-s+a+3*b-E
assert [pair(x, leaf) for x in [V-s, a, b, E]] == [0, 1, 0, 1]
# Model of the degree-two quotient, conjugate points at 0 and infinity.
u = symbols("u", nonzero=True)
quotient = u + 1/u
residue = simplify(1/(u*diff(quotient, u)))
assert simplify(residue.subs(u, 1/u) + residue) == 0
# After removing T+f_alpha a horizontal residual cuts a linear form
# on that fibre. Its values at two distinct proper points determine it.
alpha, centre = symbols("alpha centre")
assert Matrix([[1, alpha], [1, centre]]).det() == centre - alpha
assert pair(2*T + 4*f - T - f, f) == 1
assert pair(H-2*E, F) == -1
print("D4: conductor divisor, conjugate residue, double fibre and third branch PASS")

# For the remaining contracted-end geometry, distinguish two proper
# fibre centres from a second centre in the fibre direction.
contracted_chain = [a-b, T-a, E]
for extension in ([e1-e3], [e2-e3, e1-e2]):
    chain = contracted_chain + list(extension)
    assert all(pair(P, root) == 0 for root in chain)
    for i, left in enumerate(chain):
        for j, right in enumerate(chain):
            expected = -2 if i == j else int(abs(i-j) == 1)
            assert pair(left, right) == expected
print("Contracted-end same-fibre extensions: proper pair A4, satellite pair A5.")
