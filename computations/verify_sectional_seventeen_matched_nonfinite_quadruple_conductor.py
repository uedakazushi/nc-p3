"""Verify the transverse discriminant and its square-unit leading coefficient."""
import sympy as sp

u, v, w, beta, a, b, c, d = sp.symbols("u v w beta a b c d")
coeff_u = a * w**3
coeff_uv = beta * w**2 + b * w**3 + d * w**4
coeff_v = c * w**3
transverse = coeff_u * u**2 + coeff_uv * u * v + coeff_v * v**2
disc = sp.discriminant(transverse.subs(v, 1), u)
assert sp.expand(disc - (coeff_uv**2 - 4 * coeff_u * coeff_v)) == 0
unit = sp.cancel(disc / w**4)
assert unit.subs(w, 0) == beta**2
# Check the first three terms in the Hensel square root with arbitrary jets.
root = beta + b * w + (d - 2 * a * c / beta) * w**2
assert sp.series(root**2 - unit, w, 0, 3).removeO().expand() == 0
print("Verified the fourth-order transverse discriminant and split quadratic algebra.")
