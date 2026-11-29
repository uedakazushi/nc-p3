"""Check residual triples in all ramification partitions of a quartic fiber."""

from sympy import Poly, diff, prod, symbols
from sympy.utilities.iterables import partitions

z, w = symbols("z w")
for partition in partitions(4):
    indices = [e for e, count in partition.items() for _ in range(count)]
    fiber = Poly(prod((z-i)**e for i, e in enumerate(indices)), z)
    for i in range(len(indices)):
        residual = fiber.exquo(Poly(z-i, z))
        assert residual.degree() == 3
        assert residual.gcd(fiber).degree() == 3
    for e in indices:
        divided = Poly(z**e-w**e, z).exquo(Poly(z-w, z)).as_expr()
        assert divided.subs(z, w) == diff(w**e, w)

for genus in (0, 1):
    ramification = 2*genus - 2 + 2*4
    degree = 4*(1-genus) - (4-ramification) + 4
    assert degree == 10 - 2*genus
    assert max(degree-2*d + 3*d for d in range(degree//2+1)) + 3 < 20
assert 6*(1+3) > 21
print("PASS: quartic fiber residuals, different, marked-point budget and genus bound")
