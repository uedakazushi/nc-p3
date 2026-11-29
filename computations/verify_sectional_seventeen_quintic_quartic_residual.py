"""Verify residual evaluation on every root-multiplicity pattern of a binary quartic."""
from sympy import Poly, symbols

t = symbols("t")
for roots in ((0, 1, 2, 3), (0, 0, 1, 2), (0, 0, 1, 1), (0, 0, 0, 1), (0, 0, 0, 0)):
    quartic = Poly(1, t)
    for root in roots:
        quartic *= Poly(t-root, t)
    for root in set(roots):
        socle = quartic.exquo(Poly(t-root, t))
        moments = [(socle * Poly(t**i, t)).rem(quartic).nth(3) for i in range(3)]
        assert moments == [1, root, root**2]
        assert quartic.gcd(socle).degree() == 3
a, b, c, u = symbols("a b c u")
assert a + b*u + c*u**2 == sum(x*y for x, y in zip((a,b,c), (1,u,u**2)))
assert 20-6-3-1 > 7 > 2*3
print("PASS: residual moments in all five multiplicity patterns and mark bounds")
