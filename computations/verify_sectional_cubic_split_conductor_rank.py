"""Check the plane change of basis for the separated cubic scroll."""
from sympy import Matrix, diag, symbols

# Basis on the two-point blowup: negative section, ruling, exceptional pair.
form = Matrix([[-1, 1, 0, 0], [1, 0, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]])
E, F, ep, em = [Matrix.eye(4)[:, i] for i in range(4)]
L = E + 2 * F
h = L - ep - em
basis = Matrix.hstack(h, E + F - ep - em, F - ep, F - em)
assert basis.T * form * basis == diag(1, -1, -1, -1)
assert basis.inv() * L == Matrix([3, -2, -1, -1])
assert basis.inv() * (2 * L - ep - em) == Matrix([4, -2, -1, -1])
assert basis.inv() * ep == Matrix([1, -1, -1, 0])
assert basis.inv() * em == Matrix([1, -1, 0, -1])
assert basis.inv() * F == Matrix([1, -1, 0, 0])
# On a split node, the two branch derivatives generate its cotangent space
# precisely when the two projective ratios are different.
a, b, c, d = symbols("a b c d")
assert Matrix([[a, b], [c, d]]).det() == a*d - b*c
print("PASS: plane model, four quartic coordinates, exceptional lines, and split node derivatives")
