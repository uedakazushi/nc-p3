"""Check the incidence bounds and the fixed cubic used at plane degree five."""
from itertools import product

from sympy import Matrix, factor, symbols


assert all(20-3-3-3*(5-d)-1 > 0 for d in (1, 2))
assert 20-3-6-1 > max(8, 4+3)
assert 20-3-3-1 == 13
for k in range(7):
    for m in range(k+1):
        for identically_zero in range(m+1):
            cost = 2*(6-k)-identically_zero + 2*m+identically_zero
            assert cost <= 12
assert max(6*2, 5+3) < 13

# A cubic residual factor imposes three Hankel relations also for
# repeated roots. The weights and the cubic coefficients are arbitrary.
a, b, c, x0, x1, x2 = symbols("a b c x0 x1 x2")
moments = [x0, x1, x2]
for i in range(3):
    moments.append(-a*moments[i]-b*moments[i+1]-c*moments[i+2])
hankel = Matrix(3, 4, lambda i, j: moments[i+j])
g = Matrix([a, b, c, 1])
assert (hankel*g).applyfunc(factor) == Matrix.zeros(3, 1)
leading_minor = hankel[:, :3].det()
assert leading_minor != 0
for j in range(4):
    minor = hankel[:, [i for i in range(4) if i != j]].det()
    assert factor((-1)**(3-j)*minor - g[j]*leading_minor) == 0

# A double labelled fibre is the only one with two disjoint contracted
# (-2)-curves. Two such fibres are necessary for four different bad marks.
assert [(r, s) for r, s in product((1, 2), repeat=2) if r+s >= 4] == [(2, 2)]
assert 20-3-1 == 16 and 10-6 >= 3
print("Low-degree exclusions, quartic cone budget and quintic Hankel restriction verified")
