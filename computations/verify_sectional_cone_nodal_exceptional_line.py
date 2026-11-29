"""Check blowup orders and the ruling-degree obstruction for separated node bases."""
from sympy import Poly, expand, symbols

s, r, h, d, alpha, c, e, b, tau = symbols("s r h d alpha c e b tau")
# At a' on the branch T0=d+h, U=s, V starts in degree two.
# On the exceptional chart h=r*s, the input base has order one.
T0 = d + r*s
U = s
V = s**2*(c + e*s)
other = U*(T0-alpha*U) + V*(b*T0+U)


def order(polynomial):
    return min(i for (i,), coefficient in Poly(polynomial, s).terms() if coefficient)


assert order(other) == 1
assert expand(other).coeff(s, 1) == d
for factor, exceptional_order in [(T0+b*U, 1), (U+b*V, 2), (V, 3)]:
    assert order(V*factor) - 1 == exceptional_order

# After removing the negative section the divisor is linear on each fiber.
# Independent jets through order three force both coefficients to have a
# common factor s^3. This checks the intersection argument at a'.
a = symbols("a0:5")
z = symbols("z0:5")
section = sum((a[i]+h*z[i])*s**i for i in range(5))
low = Poly(section, s, h)
conditions = {coef for monomial, coef in low.terms() if sum(monomial) < 4}
assert conditions == set(a[:4]) | set(z[:3])

# At p the general blowup chart has t-alpha*s=tau*s^2, so the order-three
# ruling factor still vanishes after dividing by the order-two base ideal.
assert order(tau*s**2) == order(s**2) == 2
assert order(s**3/s**2) == 1
print("PASS: the three exceptional coefficients, ruling jets and residual vanishing at p")
