"""Check the surface, point modification and residual pencil calculations."""

import sympy as sp


def pairing(left, right):
    return left[0] * right[0] - sum(a * b for a, b in zip(left[1:], right[1:]))


# Total transform basis of a five-centre del Pezzo model, followed by b.
p = sp.Matrix([3, -1, -1, -1, -1, -1, 0])
t = sp.Matrix([0, 0, 0, 0, 0, 1, 0])
f = sp.Matrix([1, -1, 0, 0, 0, 0, 0])
b = sp.Matrix([0, 0, 0, 0, 0, 0, 1])
h0 = p + f + t
h = h0 - b
assert [pairing(p, v) for v in [p, t, f, h]] == [4, 1, 2, 7]
assert [pairing(h0, v) for v in [h0, f, t, b]] == [9, 2, 0, 0]
assert pairing(h, h) == 8 and pairing(p + t, p + t) == 5
assert pairing(p + t, t) == 0 and pairing(p - f, f) == 2

# Euler characteristics of O_B, O_B(t) and their duals into O_B(1).
n = sp.symbols("n")
def euler(degree):
    return 2 * n + degree + 1

assert euler(1) - euler(0) == 1
assert euler(2) - euler(1) == 1
s, v = sp.symbols("s v")
conic = sp.Matrix([s**2, s*v, v**2])
point = sp.Matrix([1, 0, 0])
linear_forms = sp.Matrix([[0, 1, 0], [0, 0, 1]])
assert linear_forms * point == sp.zeros(2, 1)
assert linear_forms * conic == v * sp.Matrix([s, v])
# A moving residual pencil of degree at least two, excluding the fixed-point
# pencil |2K-b| on a genus-two curve.
fixed_excess = [e for e in range(4) if 7 - 4 - e >= 2 and e != 0]
assert fixed_excess == [1]
# Positive horizontal degrees of the fixed divisor sum to two in the
# double-contact case. Every partition exceeds the remaining fixed contact.
degrees = [(1, 1), (2,)]
assert all(sum(parts) > fixed_excess[0] for parts in degrees)
print("PASS: exceptional modification, conic evaluation and horizontal contact budget")
